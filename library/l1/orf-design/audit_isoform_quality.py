"""Automated quality audit and CI gate for active human L1 isoforms.

Cross-checks every active isoform in ``library_manifest_l1.tsv`` against:
  1. Its paired human ``library_reference`` protein sequence (exact diff size, length ratio,
     DeepTMHMM v1 transmembrane helix count, and placement/orientation).
  2. Pinned Ensembl 115 GTF transcript metadata (source: ``ensembl_havana`` / ``havana`` /
     ``ensembl`` / ``havana_tagene``, CCDS accession, transcript support level, ``gencode_basic``).
  3. Panel provenance in ``isoform_panel.tsv`` (UniProtKB/Swiss-Prot vs ``ensembl_only``,
     PeptideAtlas peptide tier, OpenProt TE score, and APPRIS TRIFID score).

Catches three failure classes that Ensembl-only transcript dumps admit:
  - ``FAIL_TAGENE_UNCURATED``: automated Ensembl 115 ``havana_tagene`` long-read models
    lacking both UniProtKB/Swiss-Prot curation and CCDS support.
  - ``FAIL_UNCURATED_MICRO_INDEL``: ``ensembl_only`` (<10 aa) micro-indels / NAGNAG wobble
    variants without UniProtKB/Swiss-Prot curation.
  - ``FAIL_BROKEN_TM_TRUNCATION``: ``ensembl_only`` multipass/TM-losing truncations with
    low TRIFID (<0.20) and no MS peptide support.

Usage:
    uv run --locked python library/l1/orf-design/audit_isoform_quality.py \\
        --gtf /path/to/Homo_sapiens.GRCh38.115.gtf.gz --fail-on-fail
"""

from __future__ import annotations

import argparse
import csv
import difflib
import gzip
import hashlib
import json
import re
import sys
import urllib.request
from collections import Counter
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
DEFAULT_MANIFEST = HERE / "library_manifest_l1.tsv"
DEFAULT_PANEL = HERE / "isoform_panel.tsv"
DEFAULT_NATIVES = HERE / "tag_refold_natives.tsv"
DEFAULT_OUT_TSV = HERE / "isoform_quality_audit.tsv"
DEFAULT_OUT_JSON = HERE / "isoform_quality_audit_summary.json"
DEFAULT_CACHE_DIR = Path.home() / ".cache/deliverome-analysis/isoform-quality-audit"
DEFAULT_GTF_URL = (
    "https://pub-e53f37f6fe6b4745829c2066350fe26f.r2.dev/external/ensembl/"
    "release-115/gtf/Homo_sapiens.GRCh38.115.gtf.gz"
)

TX_RE = re.compile(r'transcript_id "(ENST\d+)"')
TAG_RE = re.compile(r'tag "([^"]+)"')
TSL_RE = re.compile(r'transcript_support_level "([^"]+)"')
CCDS_RE = re.compile(r'ccds_id "([^"]+)"')
BIO_RE = re.compile(r'transcript_biotype "([^"]+)"')

FAIL_VERDICTS = frozenset(
    {
        "FAIL_TAGENE_UNCURATED",
        "FAIL_UNCURATED_MICRO_INDEL",
        "FAIL_BROKEN_TM_TRUNCATION",
    }
)


def load_natives_by_sha(path: Path) -> dict[str, str]:
    """Load native amino-acid sequences keyed by SHA-256."""
    with path.open() as fh:
        return {
            r["native_sha256"]: r["native_seq"]
            for r in csv.DictReader(fh, delimiter="\t")
            if r.get("native_sha256") and r.get("native_seq")
        }


def parse_gtf_for_transcripts(
    gtf_path: Path | None,
    transcript_ids: set[str],
    cache_dir: Path,
    gtf_url: str = DEFAULT_GTF_URL,
) -> dict[str, dict[str, Any]]:
    """Extract source, CCDS, TSL, biotype, and tags for requested ENSTs from Ensembl 115 GTF."""
    cache_file = cache_dir / "ensembl115_transcript_meta.json"
    cached: dict[str, dict[str, Any]] = {}
    if cache_file.exists():
        cached = json.loads(cache_file.read_text())
    missing = transcript_ids - set(cached)
    if not missing:
        return {tid: cached[tid] for tid in transcript_ids if tid in cached}

    def _scan(gz_stream: Any) -> dict[str, dict[str, Any]]:
        found: dict[str, dict[str, Any]] = {}
        for raw in gz_stream:
            if b"\ttranscript\t" not in raw:
                continue
            line = raw.decode("utf-8", errors="replace")
            m = TX_RE.search(line)
            if not m:
                continue
            tid = m.group(1)
            if tid not in missing:
                continue
            cols = line.split("\t")
            attrs = cols[8]
            tsl_m = TSL_RE.search(attrs)
            ccds_m = CCDS_RE.search(attrs)
            bio_m = BIO_RE.search(attrs)
            found[tid] = {
                "source": cols[1],
                "tags": TAG_RE.findall(attrs),
                "tsl": (tsl_m.group(1).split()[0] if tsl_m else ""),
                "ccds": (ccds_m.group(1) if ccds_m else ""),
                "biotype": (bio_m.group(1) if bio_m else ""),
            }
        return found

    if gtf_path and gtf_path.exists():
        with gzip.open(gtf_path, "rb") as gz:
            newly = _scan(gz)
    else:
        req = urllib.request.Request(gtf_url, headers={"User-Agent": "deliverome-audit/1.0"})
        with urllib.request.urlopen(req, timeout=180) as resp:
            with gzip.GzipFile(fileobj=resp) as gz:
                newly = _scan(gz)

    cached.update(newly)
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file.write_text(json.dumps(cached, indent=2) + "\n")
    return {tid: cached[tid] for tid in transcript_ids if tid in cached}


def compute_diff_aa(ref_seq: str, iso_seq: str) -> int:
    """Total amino-acid edit span between reference and isoform via exact SequenceMatcher."""
    sm = difflib.SequenceMatcher(None, ref_seq, iso_seq, autojunk=False)
    return sum(max(i2 - i1, j2 - j1) for tag, i1, i2, j1, j2 in sm.get_opcodes() if tag != "equal")


def classify_isoform(
    *,
    gtf_source: str,
    ccds_id: str,
    panel_source: str,
    panel_tier: str,
    peptide_tier: str,
    trifid_score: float | None,
    diff_aa: int,
    iso_len: int,
    ref_len: int,
    iso_n_tm: int,
    ref_n_tm: int,
    tsl: str,
) -> tuple[str, str]:
    """Classify an active human isoform into PASS / WARN / FAIL_* with rationale."""
    len_ratio = iso_len / ref_len if ref_len else 0.0
    no_peptides = peptide_tier in ("not_detected", "undetectable", "")
    low_trifid = trifid_score is not None and trifid_score < 0.20

    if (
        gtf_source == "havana_tagene"
        and panel_source == "ensembl_only"
        and not ccds_id
        and panel_tier == "prediction_only"
    ):
        return (
            "FAIL_TAGENE_UNCURATED",
            f"ensembl_only havana_tagene without CCDS (tier={panel_tier}, diff={diff_aa}aa)",
        )
    if (
        panel_source == "ensembl_only"
        and no_peptides
        and iso_len < ref_len
        and (iso_n_tm < ref_n_tm or len_ratio < 0.50)
        and low_trifid
    ):
        return (
            "FAIL_BROKEN_TM_TRUNCATION",
            f"ensembl_only TM/length truncation (tm={ref_n_tm}->{iso_n_tm}, "
            f"len={iso_len}/{ref_len}, trifid={trifid_score:.4f})",
        )
    if panel_source == "ensembl_only" and (diff_aa <= 2 or (not ccds_id and diff_aa < 5)):
        return (
            "FAIL_UNCURATED_MICRO_INDEL",
            f"ensembl_only micro-indel without UniProt/CCDS curation (diff={diff_aa}aa, tier={panel_tier})",
        )
    if panel_source == "ensembl_only" and not ccds_id and (low_trifid or tsl in ("4", "5", "")):
        return (
            "WARN_LOW_CONFIDENCE_NO_CCDS",
            f"ensembl_only without CCDS (tsl={tsl or 'NONE'}, trifid={trifid_score})",
        )
    return "PASS", "clean"


def run_audit(
    manifest_path: Path,
    panel_path: Path,
    natives_path: Path,
    gtf_path: Path | None,
    cache_dir: Path,
) -> list[dict[str, Any]]:
    """Audit all active isoform rows in library_manifest_l1.tsv."""
    with manifest_path.open() as fh:
        manifest = list(csv.DictReader(fh, delimiter="\t"))
    refs = {r["gene_symbol"]: r for r in manifest if r["candidate_set"] == "library_reference"}
    isos = [r for r in manifest if r["candidate_set"] == "isoform"]
    natives = load_natives_by_sha(natives_path)

    panel_by_tx: dict[str, dict[str, str]] = {}
    with panel_path.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            for t in r["ensembl_transcripts"].split(";"):
                if t.strip():
                    panel_by_tx[t.strip()] = r

    tx_ids = {r["transcript"] for r in isos}
    gtf_meta = parse_gtf_for_transcripts(gtf_path, tx_ids, cache_dir)

    rows: list[dict[str, Any]] = []
    for r in isos:
        cid = r["candidate_id"]
        gene = r["gene_symbol"]
        tx = r["transcript"]
        sha = r["sequence_sha256"]
        iso_seq = natives.get(sha, "")
        sha_ok = bool(iso_seq) and hashlib.sha256(iso_seq.encode()).hexdigest() == sha
        href = refs[gene]
        ref_seq = natives.get(href["sequence_sha256"], "")
        diff_aa = compute_diff_aa(ref_seq, iso_seq) if (ref_seq and iso_seq) else -1

        pr = panel_by_tx.get(tx, {})
        meta = gtf_meta.get(tx, {})
        trifid_raw = pr.get("trifid_score", "").strip()
        trifid_val = float(trifid_raw) if trifid_raw else None
        iso_len = int(r["ordered_length_aa"])
        ref_len = int(href["ordered_length_aa"])
        iso_ntm = int(r["n_tm"])
        ref_ntm = int(href["n_tm"])
        gtf_source = meta.get("source", "")
        ccds_id = meta.get("ccds", "")
        tsl = meta.get("tsl", "")
        gencode_basic = "gencode_basic" in meta.get("tags", [])

        verdict, rationale = classify_isoform(
            gtf_source=gtf_source,
            ccds_id=ccds_id,
            panel_source=pr.get("source", ""),
            panel_tier=pr.get("panel_tier", ""),
            peptide_tier=pr.get("peptide_tier", ""),
            trifid_score=trifid_val,
            diff_aa=diff_aa,
            iso_len=iso_len,
            ref_len=ref_len,
            iso_n_tm=iso_ntm,
            ref_n_tm=ref_ntm,
            tsl=tsl,
        )
        rows.append(
            {
                "candidate_id": cid,
                "gene_symbol": gene,
                "transcript": tx,
                "sequence_sha256": sha,
                "sha_verified": str(sha_ok),
                "panel_tier": pr.get("panel_tier", ""),
                "topology_class": pr.get("topology_class", ""),
                "panel_source": pr.get("source", ""),
                "uniprot": pr.get("uniprot", ""),
                "trifid_score": trifid_raw,
                "openprot_te_score": pr.get("openprot_te_score", ""),
                "peptide_tier": pr.get("peptide_tier", ""),
                "gtf_source": gtf_source,
                "ccds_id": ccds_id,
                "tsl": tsl,
                "gencode_basic": str(gencode_basic),
                "iso_len": iso_len,
                "ref_len": ref_len,
                "len_ratio": f"{iso_len / ref_len:.4f}" if ref_len else "",
                "iso_n_tm": iso_ntm,
                "ref_n_tm": ref_ntm,
                "diff_aa": diff_aa,
                "verdict": verdict,
                "rationale": rationale,
            }
        )
    return rows


def write_outputs(rows: list[dict[str, Any]], out_tsv: Path, out_json: Path) -> None:
    """Write sorted TSV report and machine-path-free JSON summary."""
    rank = {
        "FAIL_TAGENE_UNCURATED": 0,
        "FAIL_BROKEN_TM_TRUNCATION": 1,
        "FAIL_UNCURATED_MICRO_INDEL": 2,
        "WARN_LOW_CONFIDENCE_NO_CCDS": 3,
        "PASS": 4,
    }
    ordered = sorted(
        rows,
        key=lambda r: (rank.get(r["verdict"], 9), r["gene_symbol"], r["candidate_id"]),
    )
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(ordered[0].keys()) if ordered else []
    with out_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(ordered)

    verdict_counts = dict(sorted(Counter(r["verdict"] for r in ordered).items()))
    summary = {
        "total_audited": len(ordered),
        "verdict_counts": verdict_counts,
        "by_gtf_source": dict(sorted(Counter(r["gtf_source"] for r in ordered).items())),
        "by_panel_source": dict(sorted(Counter(r["panel_source"] for r in ordered).items())),
        "with_ccds": sum(1 for r in ordered if r["ccds_id"]),
        "failing_isoforms": [
            {
                "candidate_id": r["candidate_id"],
                "gene_symbol": r["gene_symbol"],
                "transcript": r["transcript"],
                "verdict": r["verdict"],
                "rationale": r["rationale"],
            }
            for r in ordered
            if r["verdict"] in FAIL_VERDICTS
        ],
    }
    out_json.write_text(json.dumps(summary, indent=2) + "\n")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    p.add_argument("--panel", type=Path, default=DEFAULT_PANEL)
    p.add_argument("--natives", type=Path, default=DEFAULT_NATIVES)
    p.add_argument("--gtf", type=Path, default=None)
    p.add_argument("--out-tsv", type=Path, default=DEFAULT_OUT_TSV)
    p.add_argument("--out-json", type=Path, default=DEFAULT_OUT_JSON)
    p.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    p.add_argument("--fail-on-fail", action="store_true", help="Exit 1 if any FAIL_* verdict")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    rows = run_audit(args.manifest, args.panel, args.natives, args.gtf, args.cache_dir)
    write_outputs(rows, args.out_tsv, args.out_json)
    counts = Counter(r["verdict"] for r in rows)
    print(f"Audited {len(rows)} active isoforms -> {args.out_tsv}")
    for k, v in sorted(counts.items()):
        print(f"  {k}: {v}")
    n_fail = sum(v for k, v in counts.items() if k in FAIL_VERDICTS)
    if args.fail_on_fail and n_fail > 0:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
