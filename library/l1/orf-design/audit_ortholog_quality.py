"""Automated quality and multi-database consensus audit for mouse & cyno orthologs.

Catches broken automated gene builds (e.g., Ensembl exon skips like cyno TFRC
``ENSMFAT00000020322`` / ``A0A2K5X958``, missing human exon 16 and the
Cys556-Cys558 ectodomain disulfide) that slip past whole-domain Pfam loss gates.

For every ortholog paired with its human L1 reference protein, this pipeline runs:
1. Exact global alignment (BLOSUM62, open=-11, extend=-1, free end gaps) to quantify
   internal deletions/insertions and N/C-terminal truncations or extensions.
2. Human UniProt Swiss-Prot functional-feature collision check (disulfides, TM helices,
   signal peptides, propeptides, active/binding sites, N-glycosylation, domains).
3. Multi-database consensus check against ALL NCBI RefSeq isoforms (for Macaca
   fascicularis taxon 9541 or Mus musculus taxon 10090) and UniProt Swiss-Prot
   (mouse), aligning candidate alternatives to the exact human L1 reference to detect
   whether RefSeq/Swiss-Prot repairs an exon skip, disulfide loss, or bad start/stop.
4. Reverse-direction human-reference check (flagging cases where the ortholog matches
   canonical human length while the human L1 reference is shorter, e.g., CACHD1).

Reusable on both the full v1 manifest and any newly proposed ortholog candidates:

    # Audit all active orthologs in library_manifest_l1.tsv
    uv run --locked python library/l1/orf-design/audit_ortholog_quality.py \\
        --cds-json /path/to/candidate_cds.json

    # Gate newly proposed ortholog candidates before adding them to L1
    uv run --locked python library/l1/orf-design/audit_ortholog_quality.py \\
        --candidates new_orthologs.tsv --fail-on-broken
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from Bio.Align import PairwiseAligner, substitution_matrices

HERE = Path(__file__).resolve().parent
DEFAULT_MANIFEST = HERE / "library_manifest_l1.tsv"
DEFAULT_ORDER_PLAN = HERE / "reviewer-package" / "l1_order_plan.tsv"
DEFAULT_ORDER_CATALOG = HERE / "reviewer-package" / "l1_order_catalog.tsv.gz"
DEFAULT_OUT_TSV = HERE / "ortholog_quality_audit.tsv"
DEFAULT_OUT_JSON = HERE / "ortholog_quality_audit_summary.json"
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "deliverome-analysis" / "ortholog-quality-audit"

TAG_CASSETTE_AA = "GGGGSRGVPHIVMVDAYKRYKGGGGSGGGGSPSRLEEELRRRLTEPGGGGS"
IGK_LEADER_PLUS1_AA = "METDTLLLWVLLLWVPGSTGD"

TAXON_BY_SPECIES = {"cyno": 9541, "mouse": 10090, "rhesus": 9544}
CODON_TABLE = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}

CRITICAL_FEATURE_TYPES = {
    "Disulfide bond",
    "Transmembrane",
    "Active site",
    "Binding site",
}
SECONDARY_FEATURE_TYPES = {"Signal", "Propeptide", "Domain", "Glycosylation"}


@dataclass
class AlignmentMetrics:
    """Pairwise human-vs-ortholog alignment summary."""

    human_len: int
    ortho_len: int
    aligned_cols: int
    identity: float
    human_cov: float
    h_unmatched_n: int
    h_unmatched_internal: int
    h_unmatched_c: int
    o_only_n: int
    o_only_internal: int
    o_only_c: int
    max_h_internal_gap: int
    max_o_internal_gap: int
    h_deleted_positions: set[int]
    h_internal_spans: list[tuple[int, int]]
    o_internal_spans: list[tuple[int, int]]

    @property
    def total_internal_gap(self) -> int:
        return self.h_unmatched_internal + self.o_only_internal

    @property
    def total_terminal_diff(self) -> int:
        return self.h_unmatched_n + self.h_unmatched_c + self.o_only_n + self.o_only_c


@dataclass
class FeatureCollision:
    """Human UniProt features disrupted by deletions in an ortholog alignment."""

    critical: list[str]
    secondary: list[str]

    @property
    def n_critical(self) -> int:
        return len(self.critical)


def translate_cds(cds: str) -> str:
    """Translate a coding DNA sequence, stripping any trailing stop codon."""
    dna = cds.strip().upper().replace("U", "T")
    aa = [CODON_TABLE.get(dna[i : i + 3], "X") for i in range(0, len(dna) - 2, 3)]
    seq = "".join(aa)
    return seq[:-1] if seq.endswith("*") else seq


def make_aligner() -> PairwiseAligner:
    """Return BLOSUM62 semi-global aligner matching review_ortholog_correspondence.py."""
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11.0
    aligner.extend_gap_score = -1.0
    aligner.open_left_gap_score = 0.0
    aligner.extend_left_gap_score = 0.0
    aligner.open_right_gap_score = 0.0
    aligner.extend_right_gap_score = 0.0
    return aligner


def _clean_for_blosum62(seq: str) -> str:
    allowed = set("ARNDCQEGHILKMFPSTWYVBZX")
    return "".join(ch if ch in allowed else "X" for ch in seq.upper())


def align_human_ortholog(
    human_seq: str, ortho_seq: str, aligner: PairwiseAligner | None = None
) -> AlignmentMetrics:
    """Globally align a human reference protein to an ortholog and measure all gaps."""
    aln_engine = aligner or make_aligner()
    h_clean = _clean_for_blosum62(human_seq)
    o_clean = _clean_for_blosum62(ortho_seq)
    aln = aln_engine.align(h_clean, o_clean)[0]
    h_blocks, o_blocks = aln.aligned

    if len(h_blocks) == 0:
        return AlignmentMetrics(
            len(h_clean),
            len(o_clean),
            0,
            0.0,
            0.0,
            len(h_clean),
            0,
            0,
            len(o_clean),
            0,
            0,
            0,
            0,
            set(range(1, len(h_clean) + 1)),
            [],
            [],
        )

    h_n = int(h_blocks[0][0])
    h_c = len(h_clean) - int(h_blocks[-1][1])
    o_n = int(o_blocks[0][0])
    o_c = len(o_clean) - int(o_blocks[-1][1])

    h_int_spans: list[tuple[int, int]] = []
    o_int_spans: list[tuple[int, int]] = []
    h_deleted: set[int] = set(range(1, h_n + 1)) | set(
        range(int(h_blocks[-1][1]) + 1, len(h_clean) + 1)
    )
    for i in range(len(h_blocks) - 1):
        hs, he = int(h_blocks[i][1]), int(h_blocks[i + 1][0])
        os_, oe = int(o_blocks[i][1]), int(o_blocks[i + 1][0])
        if he > hs:
            h_int_spans.append((hs + 1, he))
            h_deleted.update(range(hs + 1, he + 1))
        if oe > os_:
            o_int_spans.append((os_ + 1, oe))

    aligned_cols = 0
    identical = 0
    for (hs, he), (os_, oe) in zip(h_blocks, o_blocks, strict=True):
        span = int(he - hs)
        aligned_cols += span
        identical += sum(1 for a, b in zip(h_clean[hs:he], o_clean[os_:oe], strict=True) if a == b)

    h_int_total = sum(e - s + 1 for s, e in h_int_spans)
    o_int_total = sum(e - s + 1 for s, e in o_int_spans)
    max_h_int = max((e - s + 1 for s, e in h_int_spans), default=0)
    max_o_int = max((e - s + 1 for s, e in o_int_spans), default=0)
    identity = identical / aligned_cols if aligned_cols else 0.0
    human_cov = aligned_cols / len(h_clean) if h_clean else 0.0

    return AlignmentMetrics(
        human_len=len(h_clean),
        ortho_len=len(o_clean),
        aligned_cols=aligned_cols,
        identity=identity,
        human_cov=human_cov,
        h_unmatched_n=h_n,
        h_unmatched_internal=h_int_total,
        h_unmatched_c=h_c,
        o_only_n=o_n,
        o_only_internal=o_int_total,
        o_only_c=o_c,
        max_h_internal_gap=max_h_int,
        max_o_internal_gap=max_o_int,
        h_deleted_positions=h_deleted,
        h_internal_spans=h_int_spans,
        o_internal_spans=o_int_spans,
    )


def evaluate_feature_collisions(
    metrics: AlignmentMetrics,
    human_features: list[dict[str, Any]],
    human_seq: str | None = None,
    human_uniprot_len: int | None = None,
) -> FeatureCollision:
    """Detect human UniProt functional features lost inside ortholog deletions."""
    critical: list[str] = []
    secondary: list[str] = []
    # Skip coordinate-based UniProt feature projection if human L1 is a different-length isoform
    if human_uniprot_len and metrics.human_len != human_uniprot_len:
        return FeatureCollision(critical=[], secondary=[])
    deleted = metrics.h_deleted_positions

    for feat in human_features:
        ftype = feat.get("type", "")
        start = feat.get("start")
        end = feat.get("end")
        if start is None or end is None:
            continue
        if start > metrics.human_len or end > metrics.human_len:
            continue
        desc = (feat.get("description") or "").split(";")[0].strip()

        if ftype == "Disulfide bond":
            if human_seq and (human_seq[start - 1] != "C" or human_seq[end - 1] != "C"):
                continue
            if start in deleted or end in deleted:
                critical.append(f"DISULFID:{start}-{end}")
        elif ftype == "Transmembrane":
            lost = sum(1 for p in range(start, end + 1) if p in deleted)
            if lost >= 5:
                critical.append(f"TM:{start}-{end}(lost={lost}aa)")
        elif ftype in ("Active site", "Binding site"):
            lost = sum(1 for p in range(start, end + 1) if p in deleted)
            if lost > 0:
                critical.append(f"{ftype.upper().replace(' ', '_')}:{start}-{end}")
        elif ftype == "Signal":
            lost = sum(1 for p in range(start, end + 1) if p in deleted)
            if lost >= max(5, (end - start + 1) // 2):
                secondary.append(f"SIGNAL:{start}-{end}(lost={lost}aa)")
        elif ftype == "Domain":
            lost = sum(1 for p in range(start, end + 1) if p in deleted)
            if lost >= 10:
                label = desc or "domain"
                secondary.append(f"DOMAIN:{label}:{start}-{end}(lost={lost}aa)")
        elif ftype == "Glycosylation" and "N-linked" in desc:
            if start in deleted:
                secondary.append(f"NGLYC:{start}")
        elif ftype == "Propeptide":
            lost = sum(1 for p in range(start, end + 1) if p in deleted)
            if lost >= 10:
                secondary.append(f"PROPEP:{start}-{end}(lost={lost}aa)")

    return FeatureCollision(critical=sorted(set(critical)), secondary=sorted(set(secondary)))


def _http_get_text(
    url: str, headers: dict[str, str] | None = None, retries: int = 4, timeout: int = 25
) -> str:
    hdrs = {"User-Agent": "deliverome-ortholog-audit/1.0"}
    if headers:
        hdrs.update(headers)
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=hdrs)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except urllib.error.HTTPError as exc:
            if exc.code in (429, 500, 502, 503, 504) and attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
                continue
            raise
        except urllib.error.URLError, TimeoutError:
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
                continue
            raise
    raise RuntimeError(f"Failed GET {url}")


def _load_or_fetch_json(cache_path: Path, fetcher: Any) -> Any:
    if cache_path.exists():
        return json.loads(cache_path.read_text())
    data = fetcher()
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(data))
    return data


def fetch_human_uniprot_features(genes: list[str], cache_dir: Path) -> dict[str, dict[str, Any]]:
    """Batch-fetch canonical human Swiss-Prot length and features per gene symbol."""
    out: dict[str, dict[str, Any]] = {}
    missing = [
        g for g in sorted(set(genes)) if not (cache_dir / "uniprot_human" / f"{g}.json").exists()
    ]
    for i in range(0, len(missing), 25):
        batch = missing[i : i + 25]
        q = (
            "("
            + " OR ".join(f"gene_exact:{g}" for g in batch)
            + ") AND organism_id:9606 AND reviewed:true"
        )
        url = (
            "https://rest.uniprot.org/uniprotkb/search?query="
            + urllib.parse.quote(q)
            + "&format=json&size=100&fields=accession,gene_names,sequence,"
            "ft_disulfid,ft_transmem,ft_signal,ft_propep,ft_act_site,ft_binding,ft_domain,ft_carbohyd"
        )
        raw = json.loads(_http_get_text(url, {"Accept": "application/json"}))
        by_gene: dict[str, dict[str, Any]] = {}
        for entry in raw.get("results", []):
            gnames = [
                gn["geneName"]["value"] for gn in entry.get("genes", []) if gn.get("geneName")
            ]
            feats = []
            for f in entry.get("features", []):
                if f.get("type") in (CRITICAL_FEATURE_TYPES | SECONDARY_FEATURE_TYPES):
                    loc = f.get("location", {})
                    feats.append(
                        {
                            "type": f["type"],
                            "start": loc.get("start", {}).get("value"),
                            "end": loc.get("end", {}).get("value"),
                            "description": f.get("description", ""),
                        }
                    )
            rec = {
                "accession": entry["primaryAccession"],
                "length": entry["sequence"]["length"],
                "sequence": entry["sequence"]["value"],
                "features": feats,
            }
            for gn in gnames:
                if gn in batch and gn not in by_gene:
                    by_gene[gn] = rec
        for g in batch:
            cp = cache_dir / "uniprot_human" / f"{g}.json"
            cp.parent.mkdir(parents=True, exist_ok=True)
            cp.write_text(json.dumps(by_gene.get(g, {})))
        time.sleep(0.25)

    for g in sorted(set(genes)):
        cp = cache_dir / "uniprot_human" / f"{g}.json"
        out[g] = json.loads(cp.read_text()) if cp.exists() else {}
    return out


def fetch_mouse_swissprot_candidates(
    genes: list[str], cache_dir: Path
) -> dict[str, list[dict[str, Any]]]:
    """Batch-fetch reviewed UniProt Swiss-Prot sequences for mouse ortholog genes."""
    out: dict[str, list[dict[str, Any]]] = {}
    missing = [
        g for g in sorted(set(genes)) if not (cache_dir / "uniprot_mouse" / f"{g}.json").exists()
    ]
    for i in range(0, len(missing), 25):
        batch = missing[i : i + 25]
        q = (
            "("
            + " OR ".join(f"gene_exact:{g}" for g in batch)
            + ") AND organism_id:10090 AND reviewed:true"
        )
        url = (
            "https://rest.uniprot.org/uniprotkb/search?query="
            + urllib.parse.quote(q)
            + "&format=json&size=100&fields=accession,gene_names,sequence"
        )
        raw = json.loads(_http_get_text(url, {"Accept": "application/json"}))
        by_gene: dict[str, list[dict[str, Any]]] = {g: [] for g in batch}
        lower_map = {g.lower(): g for g in batch}
        for entry in raw.get("results", []):
            gnames = [
                gn["geneName"]["value"].lower()
                for gn in entry.get("genes", [])
                if gn.get("geneName")
            ]
            for gn in gnames:
                if gn in lower_map:
                    orig = lower_map[gn]
                    by_gene[orig].append(
                        {
                            "source": "SwissProt",
                            "accession": entry["primaryAccession"],
                            "transcript": "",
                            "length": entry["sequence"]["length"],
                            "sequence": entry["sequence"]["value"],
                        }
                    )
        for g in batch:
            cp = cache_dir / "uniprot_mouse" / f"{g}.json"
            cp.parent.mkdir(parents=True, exist_ok=True)
            cp.write_text(json.dumps(by_gene[g]))
        time.sleep(0.25)

    for g in sorted(set(genes)):
        cp = cache_dir / "uniprot_mouse" / f"{g}.json"
        out[g] = json.loads(cp.read_text()) if cp.exists() else []
    return out


def _parse_fasta(text: str) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    cur = None
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            cur = line[1:].split()[0]
            seqs[cur] = []
        elif cur is not None:
            seqs[cur].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def fetch_ncbi_refseq_candidates(
    species: str, genes: list[str], cache_dir: Path
) -> dict[str, list[dict[str, Any]]]:
    """Fetch all NCBI RefSeq protein isoforms for each gene via Datasets v2 + E-utils."""
    taxid = TAXON_BY_SPECIES[species]
    sub_dir = cache_dir / f"refseq_{species}"
    missing = [g for g in sorted(set(genes)) if not (sub_dir / f"{g}.json").exists()]
    meta_by_gene: dict[str, list[dict[str, Any]]] = {}

    for i in range(0, len(missing), 20):
        batch = missing[i : i + 20]
        sym_csv = ",".join(urllib.parse.quote(g) for g in batch)
        url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/gene/symbol/{sym_csv}/taxon/{taxid}/product_report"
        try:
            raw = json.loads(_http_get_text(url, {"Accept": "application/json"}))
        except urllib.error.HTTPError:
            raw = {"reports": []}
        lower_map = {g.lower(): g for g in batch}
        for g in batch:
            meta_by_gene[g] = []
        for rep in raw.get("reports", []):
            prod = rep.get("product") or {}
            sym = (prod.get("symbol") or "").lower()
            qsym = ((rep.get("query") or [""])[0]).lower()
            target = lower_map.get(sym) or lower_map.get(qsym)
            if not target:
                continue
            seen_prot: set[str] = set()
            for tx in prod.get("transcripts", []):
                prot = tx.get("protein") or {}
                pacc = prot.get("accession_version")
                if not pacc or pacc in seen_prot:
                    continue
                seen_prot.add(pacc)
                meta_by_gene[target].append(
                    {
                        "source": "RefSeq",
                        "accession": pacc,
                        "transcript": tx.get("accession_version", ""),
                        "length": int(prot.get("length") or 0),
                    }
                )
        time.sleep(0.35)

    # Batch-fetch protein sequences for all discovered RefSeq accessions
    all_accs = sorted({rec["accession"] for recs in meta_by_gene.values() for rec in recs})
    seqs: dict[str, str] = {}
    for i in range(0, len(all_accs), 50):
        chunk = all_accs[i : i + 50]
        url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            f"?db=protein&id={','.join(chunk)}&rettype=fasta&retmode=text"
        )
        try:
            seqs.update(_parse_fasta(_http_get_text(url)))
        except Exception:
            pass
        time.sleep(0.4)

    sub_dir.mkdir(parents=True, exist_ok=True)
    for g in missing:
        filled = []
        for rec in meta_by_gene.get(g, []):
            seq = seqs.get(rec["accession"])
            if seq:
                rec["sequence"] = seq
                rec["length"] = len(seq)
                filled.append(rec)
        (sub_dir / f"{g}.json").write_text(json.dumps(filled))

    out: dict[str, list[dict[str, Any]]] = {}
    for g in sorted(set(genes)):
        cp = sub_dir / f"{g}.json"
        out[g] = json.loads(cp.read_text()) if cp.exists() else []
    return out


def fetch_ensembl_protein_and_exons(transcript_id: str, cache_dir: Path) -> dict[str, Any]:
    """Fetch Ensembl protein sequence and coding exon count for a transcript ID."""
    clean_id = transcript_id.split(".")[0]
    cp = cache_dir / "ensembl_tx" / f"{clean_id}.json"

    def _fetch() -> dict[str, Any]:
        info = json.loads(
            _http_get_text(
                f"https://rest.ensembl.org/lookup/id/{clean_id}?expand=1",
                {"Accept": "application/json"},
                retries=2,
                timeout=10,
            )
        )
        seq_obj = json.loads(
            _http_get_text(
                f"https://rest.ensembl.org/sequence/id/{clean_id}?type=protein",
                {"Accept": "application/json"},
                retries=2,
                timeout=10,
            )
        )
        tr = info.get("Translation") or {}
        t_start, t_end = tr.get("start"), tr.get("end")
        coding_exons = 0
        for ex in info.get("Exon", []):
            if t_start is not None and t_end is not None:
                if max(ex["start"], t_start) <= min(ex["end"], t_end):
                    coding_exons += 1
        time.sleep(0.12)
        return {
            "transcript": clean_id,
            "protein": seq_obj.get("seq", ""),
            "total_exons": len(info.get("Exon", [])),
            "coding_exons": coding_exons,
        }

    return _load_or_fetch_json(cp, _fetch)


def score_candidate(
    metrics: AlignmentMetrics, collisions: FeatureCollision
) -> tuple[int, int, int, int, float]:
    """Sort key (lower is better) comparing ortholog candidates against human L1."""
    total_gap = metrics.total_internal_gap + metrics.total_terminal_diff
    return (
        collisions.n_critical,
        len(collisions.secondary),
        total_gap,
        metrics.total_internal_gap,
        -round(metrics.identity, 5),
    )


def classify_ortholog(
    cur_m: AlignmentMetrics,
    cur_c: FeatureCollision,
    best_alt: dict[str, Any] | None,
    human_uniprot_len: int | None,
    *,
    matches_canonical_sp: bool = False,
) -> tuple[str, str]:
    """Assign an actionable verdict and human-readable rationale to one ortholog."""
    reasons: list[str] = []
    if cur_c.critical:
        reasons.append("lost_critical=" + ",".join(cur_c.critical))
    if cur_m.h_unmatched_internal >= 10:
        spans = ";".join(f"{s}-{e}" for s, e in cur_m.h_internal_spans)
        reasons.append(f"h_internal_del={cur_m.h_unmatched_internal}aa({spans})")
    if cur_m.o_only_internal >= 10:
        spans = ";".join(f"{s}-{e}" for s, e in cur_m.o_internal_spans)
        reasons.append(f"o_internal_ins={cur_m.o_only_internal}aa({spans})")
    if cur_m.h_unmatched_n >= 15 or cur_m.h_unmatched_c >= 15:
        reasons.append(f"h_term_del=N:{cur_m.h_unmatched_n}/C:{cur_m.h_unmatched_c}")
    if cur_m.o_only_n >= 15 or cur_m.o_only_c >= 15:
        reasons.append(f"o_term_ext=N:{cur_m.o_only_n}/C:{cur_m.o_only_c}")

    # Check reverse direction: human L1 reference is shorter than canonical human UniProt
    if (
        human_uniprot_len
        and cur_c.n_critical == 0
        and cur_m.total_internal_gap < 10
        and cur_m.total_terminal_diff >= 20
        and abs(cur_m.ortho_len - human_uniprot_len) <= 15
        and abs(cur_m.human_len - human_uniprot_len) >= 20
    ):
        return "INFO_HUMAN_REF_SHORTER", "; ".join(
            [*reasons, f"ortho_matches_human_canonical({human_uniprot_len}aa)"]
        )

    severe_defect = (
        cur_c.n_critical > 0
        or cur_m.max_h_internal_gap >= 15
        or cur_m.max_o_internal_gap >= 15
        or cur_m.h_unmatched_internal >= 15
        or cur_m.o_only_internal >= 15
        or max(cur_m.h_unmatched_n, cur_m.h_unmatched_c, cur_m.o_only_n, cur_m.o_only_c) >= 20
    )
    moderate_defect = (
        len(cur_c.secondary) > 0 or cur_m.total_internal_gap >= 5 or cur_m.total_terminal_diff >= 10
    )

    if best_alt is not None:
        alt_m: AlignmentMetrics = best_alt["metrics"]
        alt_c: FeatureCollision = best_alt["collisions"]
        crit_fixed = cur_c.n_critical - alt_c.n_critical
        int_saved = cur_m.total_internal_gap - alt_m.total_internal_gap
        term_saved = cur_m.total_terminal_diff - alt_m.total_terminal_diff
        total_saved = int_saved + term_saved
        # Never treat a lower-identity minor splice isoform or unreviewed XP_ prediction as a
        # "repair" of an ortholog that already exact-matches the reviewed canonical Swiss-Prot
        # protein with zero lost critical domains/disulfides/TMs (e.g., mouse OLR1 3-repeat neck,
        # FCER2 stalk repeat, CD300LF, CD33 canonical Q63994).
        canonical_sp_protected = matches_canonical_sp and cur_c.n_critical == 0
        alt_drops_identity = alt_m.identity < cur_m.identity - 0.02
        alt_is_unreviewed_xp = str(best_alt.get("accession", "")).startswith("XP_")
        strictly_better = (
            not canonical_sp_protected
            and not alt_drops_identity
            and not (matches_canonical_sp and alt_is_unreviewed_xp)
            and (
                (crit_fixed > 0 and total_saved >= 0)
                or (crit_fixed >= 0 and int_saved >= 10 and total_saved >= 10)
                or (crit_fixed >= 0 and int_saved >= 0 and term_saved >= 15)
            )
        )
        if strictly_better and severe_defect:
            return "FAIL_BROKEN_REFSEQ_FIX", "; ".join(
                [*reasons, f"repaired_by={best_alt['accession']}({alt_m.ortho_len}aa)"]
            )
        if strictly_better and moderate_defect:
            return "WARN_SUBOPTIMAL_REFSEQ_ALT", "; ".join(
                [*reasons, f"improved_by={best_alt['accession']}({alt_m.ortho_len}aa)"]
            )

    if severe_defect:
        return "WARN_UNRESOLVED_DEFECT", "; ".join([*reasons, "no_closer_refseq"])
    if moderate_defect and (cur_c.secondary or cur_m.total_internal_gap >= 10):
        return "WARN_MINOR_GAP", "; ".join(reasons)
    return "PASS", "; ".join(reasons) if reasons else "clean"


def load_cds_sequences(cds_json: Path | None) -> dict[str, str]:
    """Load translated protein sequences keyed by manifest_key from candidate_cds.json."""
    if not cds_json or not cds_json.exists():
        return {}
    raw = json.loads(cds_json.read_text())
    out: dict[str, str] = {}
    for key, val in raw.items():
        if isinstance(val, dict) and val.get("cds"):
            out[key] = translate_cds(val["cds"])
    return out


def load_catalog_native_sequences(catalog_path: Path | None) -> dict[str, str]:
    """Recover untagged native protein sequences by design_id from l1_order_catalog.tsv.gz."""
    if not catalog_path or not catalog_path.exists():
        return {}
    chosen: dict[str, dict[str, str]] = {}
    with gzip.open(catalog_path, "rt") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            did = row.get("design_id", "")
            if not did:
                continue
            is_snorkel = "snorkel" in (row.get("placement") or "").lower()
            if did not in chosen or (
                "snorkel" in (chosen[did].get("placement") or "").lower() and not is_snorkel
            ):
                chosen[did] = row
    out: dict[str, str] = {}
    for did, row in chosen.items():
        seq = (row.get("tagged_protein_aa") or "").strip()
        if TAG_CASSETTE_AA in seq:
            seq = seq.replace(TAG_CASSETTE_AA, "", 1)
        if (
            seq.startswith(IGK_LEADER_PLUS1_AA)
            and "swap" not in (row.get("placement") or "").lower()
        ):
            seq = seq[len(IGK_LEADER_PLUS1_AA) :]
        if seq:
            out[did] = seq
    return out


def load_native_sequences_by_sha(natives_path: Path | None) -> dict[str, str]:
    """Load untagged native protein sequences keyed by SHA-256 from tag_refold_natives.tsv."""
    if not natives_path or not natives_path.exists():
        return {}
    return {
        row["native_sha256"]: row["native_seq"]
        for row in csv.DictReader(natives_path.open(), delimiter="\t")
        if row.get("native_sha256") and row.get("native_seq")
    }


def resolve_manifest_entries(
    manifest_path: Path,
    cds_seqs: dict[str, str],
    catalog_seqs: dict[str, str],
    cache_dir: Path,
) -> list[dict[str, Any]]:
    """Load active mouse/cyno orthologs + paired human L1 references from the manifest."""
    rows = list(csv.DictReader(manifest_path.open(), delimiter="\t"))
    natives_by_sha = load_native_sequences_by_sha(manifest_path.parent / "tag_refold_natives.tsv")
    human_by_gene = {r["gene_symbol"]: r for r in rows if r["candidate_set"] == "library_reference"}
    orths = [r for r in rows if r["candidate_set"] == "ortholog"]
    entries: list[dict[str, Any]] = []

    for r in orths:
        gene = r["gene_symbol"]
        h_row = human_by_gene[gene]
        h_seq = (
            cds_seqs.get(h_row["manifest_key"])
            or natives_by_sha.get(h_row.get("sequence_sha256", ""))
            or catalog_seqs.get(h_row["candidate_id"])
            or fetch_ensembl_protein_and_exons(h_row["transcript"], cache_dir)["protein"]
        )
        o_seq = (
            cds_seqs.get(r["manifest_key"])
            or natives_by_sha.get(r.get("sequence_sha256", ""))
            or catalog_seqs.get(r["candidate_id"])
            or fetch_ensembl_protein_and_exons(r["transcript"], cache_dir)["protein"]
        )
        sha = hashlib.sha256(o_seq.encode()).hexdigest()
        sha_ok = sha == r.get("sequence_sha256", "")

        entries.append(
            {
                "candidate_id": r["candidate_id"],
                "species": r["species"],
                "gene_symbol": gene,
                "manifest_key": r["manifest_key"],
                "transcript": r["transcript"],
                "human_transcript": h_row["transcript"],
                "human_seq": h_seq,
                "ortho_seq": o_seq,
                "sequence_sha256": sha,
                "sha_verified": sha_ok,
            }
        )
    return entries


def load_custom_candidates(
    candidates_tsv: Path,
    manifest_path: Path,
    cds_seqs: dict[str, str],
    cache_dir: Path,
) -> list[dict[str, Any]]:
    """Load newly proposed mouse/cyno ortholog candidates from a user TSV."""
    rows = list(csv.DictReader(manifest_path.open(), delimiter="\t"))
    human_by_gene = {r["gene_symbol"]: r for r in rows if r["candidate_set"] == "library_reference"}
    entries: list[dict[str, Any]] = []
    for idx, r in enumerate(csv.DictReader(candidates_tsv.open(), delimiter="\t"), 1):
        gene = r["gene_symbol"].strip()
        species = r["species"].strip().lower()
        h_row = human_by_gene.get(gene)
        h_seq = r.get("human_seq", "").strip()
        h_tx = h_row["transcript"] if h_row else r.get("human_transcript", "")
        if not h_seq and h_row:
            h_seq = (
                cds_seqs.get(h_row["manifest_key"])
                or fetch_ensembl_protein_and_exons(h_row["transcript"], cache_dir)["protein"]
            )
        o_seq = r.get("protein_seq", "").strip()
        if not o_seq and r.get("cds", "").strip():
            o_seq = translate_cds(r["cds"])
        if not o_seq and r.get("transcript", "").strip():
            o_seq = fetch_ensembl_protein_and_exons(r["transcript"], cache_dir)["protein"]
        entries.append(
            {
                "candidate_id": r.get("candidate_id") or f"cand-{idx}",
                "species": species,
                "gene_symbol": gene,
                "manifest_key": r.get("manifest_key") or f"ort:{species}:{gene}",
                "transcript": r.get("transcript", ""),
                "human_transcript": h_tx,
                "human_seq": h_seq,
                "ortho_seq": o_seq,
                "sequence_sha256": hashlib.sha256(o_seq.encode()).hexdigest(),
                "sha_verified": True,
            }
        )
    return entries


def load_plate_map(order_plan_path: Path) -> dict[str, str]:
    """Map design_id -> 'Plate X Well Y' from l1_order_plan.tsv."""
    if not order_plan_path.exists():
        return {}
    out: dict[str, str] = {}
    for r in csv.DictReader(order_plan_path.open(), delimiter="\t"):
        did = r.get("design_id", "")
        if did and did not in out:
            out[did] = f"P{r['plate']}:{r['well']}"
    return out


def audit_entries(
    entries: list[dict[str, Any]],
    cache_dir: Path,
    plate_map: dict[str, str],
    check_exons_on_flagged: bool = True,
) -> list[dict[str, Any]]:
    """Run all quality, feature-collision, and RefSeq/Swiss-Prot consensus checks."""
    aligner = make_aligner()
    all_genes = [e["gene_symbol"] for e in entries]
    cyno_genes = [e["gene_symbol"] for e in entries if e["species"] == "cyno"]
    mouse_genes = [e["gene_symbol"] for e in entries if e["species"] == "mouse"]

    human_up = fetch_human_uniprot_features(all_genes, cache_dir)
    print(f"Fetched human UniProt features for {len(human_up)} genes", flush=True)
    refseq_by_sp = {
        "cyno": fetch_ncbi_refseq_candidates("cyno", cyno_genes, cache_dir) if cyno_genes else {},
        "mouse": fetch_ncbi_refseq_candidates("mouse", mouse_genes, cache_dir)
        if mouse_genes
        else {},
    }
    # Close-relative Macaca mulatta fallback for cyno genes lacking a M. fascicularis RefSeq record
    cyno_no_rs = [g for g in cyno_genes if not refseq_by_sp["cyno"].get(g)]
    rhesus_fallback = (
        fetch_ncbi_refseq_candidates("rhesus", cyno_no_rs, cache_dir) if cyno_no_rs else {}
    )
    for g, recs in rhesus_fallback.items():
        for rec in recs:
            rec["source"] = "RefSeq(rhesus)"
        if recs:
            refseq_by_sp["cyno"][g] = recs
    print(
        f"Fetched NCBI RefSeq isoforms: cyno={sum(len(v) for v in refseq_by_sp['cyno'].values())}, "
        f"mouse={sum(len(v) for v in refseq_by_sp['mouse'].values())}",
        flush=True,
    )
    mouse_sp = fetch_mouse_swissprot_candidates(mouse_genes, cache_dir) if mouse_genes else {}
    print(
        f"Fetched mouse Swiss-Prot candidates: {sum(len(v) for v in mouse_sp.values())}", flush=True
    )

    results: list[dict[str, Any]] = []
    for e in entries:
        gene = e["gene_symbol"]
        sp = e["species"]
        h_seq = e["human_seq"]
        o_seq = e["ortho_seq"]
        h_info = human_up.get(gene, {})
        h_feats = h_info.get("features", [])
        h_up_len = h_info.get("length")

        cur_m = align_human_ortholog(h_seq, o_seq, aligner)
        cur_c = evaluate_feature_collisions(cur_m, h_feats, h_seq, h_up_len)

        # Evaluate RefSeq (+ mouse SwissProt) alternatives
        alts = list(refseq_by_sp.get(sp, {}).get(gene, []))
        if sp == "mouse":
            alts.extend(mouse_sp.get(gene, []))
        best_alt: dict[str, Any] | None = None
        best_score = score_candidate(cur_m, cur_c)
        for alt in alts:
            aseq = alt.get("sequence", "")
            if not aseq or aseq == o_seq:
                continue
            # Skip wildly truncated RefSeq models to keep alignment fast
            if len(aseq) < 0.5 * len(h_seq) or len(aseq) > 1.8 * len(h_seq):
                continue
            am = align_human_ortholog(h_seq, aseq, aligner)
            ac = evaluate_feature_collisions(am, h_feats, h_seq, h_up_len)
            sc = score_candidate(am, ac)
            if sc < best_score:
                best_score = sc
                best_alt = {**alt, "metrics": am, "collisions": ac}

        matches_canonical_sp = sp == "mouse" and any(
            alt.get("sequence", "") == o_seq for alt in mouse_sp.get(gene, [])
        )
        verdict, rationale = classify_ortholog(
            cur_m, cur_c, best_alt, h_up_len, matches_canonical_sp=matches_canonical_sp
        )

        h_exons, o_exons = "", ""
        if check_exons_on_flagged and verdict != "PASS":
            if e.get("human_transcript", "").startswith("ENST"):
                try:
                    h_exons = str(
                        fetch_ensembl_protein_and_exons(e["human_transcript"], cache_dir)[
                            "coding_exons"
                        ]
                    )
                except Exception:
                    pass
            if e.get("transcript", "").startswith(("ENSMFAT", "ENSMUST")):
                try:
                    o_exons = str(
                        fetch_ensembl_protein_and_exons(e["transcript"], cache_dir)["coding_exons"]
                    )
                except Exception:
                    pass

        results.append(
            {
                "candidate_id": e["candidate_id"],
                "species": sp,
                "gene_symbol": gene,
                "plate_well": plate_map.get(e["candidate_id"], ""),
                "transcript": e["transcript"],
                "verdict": verdict,
                "human_len": cur_m.human_len,
                "human_uniprot_len": h_up_len or "",
                "ortho_len": cur_m.ortho_len,
                "identity": f"{cur_m.identity:.4f}",
                "human_cov": f"{cur_m.human_cov:.4f}",
                "h_del_n": cur_m.h_unmatched_n,
                "h_del_int": cur_m.h_unmatched_internal,
                "h_del_c": cur_m.h_unmatched_c,
                "o_ins_n": cur_m.o_only_n,
                "o_ins_int": cur_m.o_only_internal,
                "o_ins_c": cur_m.o_only_c,
                "max_h_int_gap": cur_m.max_h_internal_gap,
                "max_o_int_gap": cur_m.max_o_internal_gap,
                "critical_feature_losses": ";".join(cur_c.critical),
                "secondary_feature_losses": ";".join(cur_c.secondary),
                "human_coding_exons": h_exons,
                "ortho_coding_exons": o_exons,
                "best_alt_source": best_alt["source"] if best_alt else "",
                "best_alt_acc": best_alt["accession"] if best_alt else "",
                "best_alt_tx": best_alt["transcript"] if best_alt else "",
                "best_alt_len": best_alt["metrics"].ortho_len if best_alt else "",
                "best_alt_int_gap": best_alt["metrics"].total_internal_gap if best_alt else "",
                "best_alt_term_diff": best_alt["metrics"].total_terminal_diff if best_alt else "",
                "best_alt_identity": f"{best_alt['metrics'].identity:.4f}" if best_alt else "",
                "best_alt_crit_losses": (
                    ";".join(best_alt["collisions"].critical) if best_alt else ""
                ),
                "sequence_sha256": e["sequence_sha256"],
                "sha_verified": str(e["sha_verified"]),
                "rationale": rationale,
            }
        )
    return results


def write_outputs(rows: list[dict[str, Any]], out_tsv: Path, out_json: Path) -> None:
    """Write TSV report and machine-path-free JSON summary."""
    severity_rank = {
        "FAIL_BROKEN_REFSEQ_FIX": 0,
        "WARN_UNRESOLVED_DEFECT": 1,
        "WARN_SUBOPTIMAL_REFSEQ_ALT": 2,
        "INFO_HUMAN_REF_SHORTER": 3,
        "WARN_MINOR_GAP": 4,
        "PASS": 5,
    }
    ordered = sorted(
        rows,
        key=lambda r: (
            severity_rank.get(r["verdict"], 9),
            r["species"],
            -(int(r["h_del_int"]) + int(r["o_ins_int"])),
            r["gene_symbol"],
        ),
    )
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(ordered[0].keys()) if ordered else []
    with out_tsv.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(ordered)

    by_verdict: dict[str, int] = {}
    by_sp_verdict: dict[str, dict[str, int]] = {"cyno": {}, "mouse": {}}
    for r in ordered:
        v = r["verdict"]
        by_verdict[v] = by_verdict.get(v, 0) + 1
        sp = r["species"]
        by_sp_verdict.setdefault(sp, {})
        by_sp_verdict[sp][v] = by_sp_verdict[sp].get(v, 0) + 1

    summary = {
        "total_audited": len(ordered),
        "verdict_counts": by_verdict,
        "by_species": by_sp_verdict,
        "fail_broken_refseq_fix": [
            {
                "candidate_id": r["candidate_id"],
                "species": r["species"],
                "gene_symbol": r["gene_symbol"],
                "plate_well": r["plate_well"],
                "human_len": r["human_len"],
                "ortho_len": r["ortho_len"],
                "best_alt_acc": r["best_alt_acc"],
                "best_alt_len": r["best_alt_len"],
                "rationale": r["rationale"],
            }
            for r in ordered
            if r["verdict"] == "FAIL_BROKEN_REFSEQ_FIX"
        ],
    }
    out_json.write_text(json.dumps(summary, indent=2) + "\n")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    p.add_argument("--order-plan", type=Path, default=DEFAULT_ORDER_PLAN)
    p.add_argument("--order-catalog", type=Path, default=DEFAULT_ORDER_CATALOG)
    p.add_argument("--cds-json", type=Path, default=None)
    p.add_argument(
        "--candidates", type=Path, default=None, help="Optional TSV of new candidates to gate"
    )
    p.add_argument("--out-tsv", type=Path, default=DEFAULT_OUT_TSV)
    p.add_argument("--out-json", type=Path, default=DEFAULT_OUT_JSON)
    p.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    p.add_argument("--no-exon-check", action="store_true")
    p.add_argument(
        "--fail-on-broken", action="store_true", help="Exit 1 if any FAIL_BROKEN_REFSEQ_FIX"
    )
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    cds_seqs = load_cds_sequences(args.cds_json)
    catalog_seqs = load_catalog_native_sequences(args.order_catalog)
    if args.candidates:
        entries = load_custom_candidates(args.candidates, args.manifest, cds_seqs, args.cache_dir)
    else:
        entries = resolve_manifest_entries(args.manifest, cds_seqs, catalog_seqs, args.cache_dir)
    print(
        f"Resolved {len(entries)} ortholog entries (SHA verified: {sum(e['sha_verified'] for e in entries)}/{len(entries)})",
        flush=True,
    )
    plate_map = load_plate_map(args.order_plan)
    rows = audit_entries(
        entries,
        cache_dir=args.cache_dir,
        plate_map=plate_map,
        check_exons_on_flagged=not args.no_exon_check,
    )
    write_outputs(rows, args.out_tsv, args.out_json)

    counts: dict[str, int] = {}
    for r in rows:
        counts[r["verdict"]] = counts.get(r["verdict"], 0) + 1
    print(f"Audited {len(rows)} orthologs -> {args.out_tsv}")
    for k, v in sorted(counts.items()):
        print(f"  {k}: {v}")
    if args.fail_on_broken and counts.get("FAIL_BROKEN_REFSEQ_FIX", 0) > 0:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
