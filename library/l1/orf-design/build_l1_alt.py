"""Build the parallel ``l1-alt`` (2x ALFA) surfaceome ORF library from the frozen L1 order.

Produces a complete synthesis-ready parallel version of the L1 library (`3,357` constructs across
`2,731` built CDSs / `35` plates) in which the 51-aa `SpyTag003-ALFA` cassette (`153 bp`) is
replaced with a 53-aa `2x ALFA` cassette (`159 bp` default):

    GGGS (diversified) - ALFA1 (fixed, diverged) - (GGGGS)3 (diversified) - ALFA2 (fixed p003) - GGGS (diversified)

* ``ALFA2`` keeps the experimentally validated ``p003`` ``P-ALFA-P`` codon sequence
  (``CCCAGTCGCCTCGAAGAAGAGCTCAGGCGGAGACTGACAGAGCCT``, 45 nt).
* ``ALFA1`` keeps a single fixed, high-frequency human codon sequence maximally diverged from
  ``ALFA2`` (``CCTTCAAGATTGGAGGAGGAATTGCGCAGACGGTTGACCGAACCA``, 45 nt; 0/15 codons shared,
  48.9% nt identity, max exact shared k-mer = 4 nt, zero intramolecular repeats).
* All three linker tracts (outer ``GGGS`` flanks and internal ``(GGGGS)n`` spacer) are
  synonymously diversified per construct (``l1_alt_cassette_encodings.tsv``): 3,357/3,357 unique
  internal ``(GGGGS)n`` linkers with minimized 20-mer reuse, balanced least-used ``GGGS`` assignment
  per shared-flank group (e.g. Igk and C-terminal arms), zero homopolymers >= 5 nt inside cassettes,
  zero sense/antisense splice donors, zero poly(A) motifs, zero Type IIS/cloning sites, and 0 Twist Not Accepted.

All 1,918 cleavable-leader constructs (`N after SP`, `multipass`, `type3 igk_tag`) were verified
with SignalP 6.0 (`l1_alt_2xalfa_gggs_2026_11_30` + `l1_alt_2xalfa_igk_fix62_2026_11_30`):
* `565/565` `multipass_igk`, `241/241` `nterm_igk_swap`, `38/38` `type3_igk`, and `1,012/1,074`
  `nterm_native_site` constructs retain clean upstream cleavage (`p >= 0.50`).
* The `62` `nterm_native_site` constructs whose native SP weakened/shifted/dropped under
  `GGGS-ALFA` are rescued via `igk_swap` (`l1_alt_igk_swaps.tsv`), verified `62/62` passing.

Usage:
    uv run --locked python build_l1_alt.py
    uv run --locked python build_l1_alt.py --publish
    uv run --locked python build_l1_alt.py --check
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import synthesis_compliance as sc  # noqa: E402

from deliverome_analysis.cloning import plasmid_qc as qc  # noqa: E402
from deliverome_analysis.cloning import seqtools  # noqa: E402
from deliverome_analysis.core import s3  # noqa: E402

CAS_OLD_AA = "GGGGSRGVPHIVMVDAYKRYKGGGGSGGGGSPSRLEEELRRRLTEPGGGGS"
ENZYMES = list(qc.DOMESTICATION_ENZYMES)
LEADER_NT = qc.IGK_LEADER_NT
PLUS1_NT = qc.IGK_PLUS1_NT
LEADER_AA = qc.IGK_LEADER_AA
PLUS1_AA = qc.IGK_PLUS1_AA

ALFA_AA = "PSRLEEELRRRLTEP"
#: Fixed ALFA1: high-frequency human codons, 0/15 codons shared with p003 ALFA2, max k-mer = 4 nt.
ALFA1_NT = "CCTTCAAGATTGGAGGAGGAATTGCGCAGACGGTTGACCGAACCA"
#: Fixed ALFA2: experimentally validated baseline L1 (p003) P-ALFA-P codon encoding.
ALFA2_NT = "CCCAGTCGCCTCGAAGAAGAGCTCAGGCGGAGACTGACAGAGCCT"

LINKER_REPEATS: dict[str, int] = {"gggs_2x": 2, "gggs_3x": 3, "gggs_4x": 4}
DEFAULT_CASSETTE = "gggs_3x"
DIVERSIFY_SEED = 2026_11_30
KMER_K = 20
FORBIDDEN_MOTIFS = ("GTAAGT", "GTGAGT", "ACTTAC", "ACTCAC", "AATAAA", "ATTAAA")
G_CODONS = ("GGT", "GGC", "GGA", "GGG")
S_CODONS = ("TCT", "TCC", "TCA", "TCG", "AGT", "AGC")

SWAPS_TSV = HERE / "l1_alt_igk_swaps.tsv"
OUT_ENCODINGS = HERE / "l1_alt_cassette_encodings.tsv"
OUT_CATALOG = HERE / "l1_alt_order_catalog.tsv.gz"
OUT_SUMMARY = HERE / "l1_alt_summary.json"
FASTA_S3_KEY = "sprint4/s4e9-orf-design-fg-panel/synthesis/2026-11-30-l1-alt-2xalfa/l1_alt_order_inserts_recoded.fasta"


def cassette_aa(cassette_name: str) -> str:
    n = LINKER_REPEATS[cassette_name]
    return f"GGGS{ALFA_AA}{'GGGGS' * n}{ALFA_AA}GGGS"


def _has_bad_motif(seq: str, max_homopolymer: int = 4) -> bool:
    if any(b * (max_homopolymer + 1) in seq for b in "ACGT"):
        return True
    if any(m in seq for m in FORBIDDEN_MOTIFS):
        return True
    return bool(seqtools.find_sites(seq, ENZYMES))


def _max_internal_repeat(seq: str, limit: int = 12) -> int:
    for k in range(limit, 5, -1):
        seen: set[str] = set()
        for i in range(len(seq) - k + 1):
            sub = seq[i : i + k]
            if sub in seen:
                return k
            seen.add(sub)
    return 0


def _clean_gggs_pool() -> list[str]:
    pool: list[str] = []
    for g1, g2, g3, s in itertools.product(G_CODONS, G_CODONS, G_CODONS, S_CODONS):
        dna = g1 + g2 + g3 + s
        if not _has_bad_motif(dna):
            pool.append(dna)
    return pool


def _read_fasta_records(path: Path) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    hdr: str | None = None
    buf: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if hdr is not None:
                out.append((hdr, "".join(buf)))
            hdr, buf = line[1:], []
        elif line.strip():
            buf.append(line.strip().upper())
    if hdr is not None:
        out.append((hdr, "".join(buf)))
    return out


def _draw_mid_linker(
    n_ggggs: int,
    gggs1: str,
    gggs2: str,
    used_kmers: Counter[str],
    rng: random.Random,
    *,
    max_gc: float = 0.78,
) -> tuple[str, int]:
    # G before another G cannot be GGG (would make GGGGG); 4th G before S can use all 4 G codons.
    g_no_ggg = ("GGT", "GGC", "GGA")
    best: tuple[int, int, str, set[str]] | None = None
    for _ in range(120):
        codons: list[str] = []
        for _u in range(n_ggggs):
            codons.extend(rng.choice(g_no_ggg) for _ in range(3))
            codons.append(rng.choice(G_CODONS))
            codons.append(rng.choice(S_CODONS))
        mid = "".join(codons)
        gc = (mid.count("G") + mid.count("C")) / len(mid)
        if gc > max_gc:
            continue
        cas = gggs1 + ALFA1_NT + mid + ALFA2_NT + gggs2
        if _has_bad_motif(cas):
            continue
        if _max_internal_repeat(cas, limit=13) >= 13:
            continue
        kmers = {mid[i : i + KMER_K] for i in range(len(mid) - KMER_K + 1)}
        partner_hits = sum(used_kmers[k] for k in kmers)
        n_hit = sum(1 for k in kmers if used_kmers[k] > 0)
        if partner_hits == 0:
            used_kmers.update(kmers)
            return mid, 0
        cand = (partner_hits, n_hit, mid, kmers)
        if best is None or cand[:2] < best[:2]:
            best = cand
    if best is not None:
        used_kmers.update(best[3])
        return best[2], best[1]
    raise RuntimeError("Failed to draw clean (GGGGS)n internal linker")


def _creates_bad_motif(left_ctx: str, seq: str, right_ctx: str, max_homopolymer: int = 4) -> bool:
    """Return True if inserting ``seq`` introduces any bad motif (within ``seq`` or across a seam)."""
    if _has_bad_motif(seq, max_homopolymer=max_homopolymer):
        return True
    window = left_ctx + seq + right_ctx
    l_end = len(left_ctx)
    r_start = l_end + len(seq)
    for b in "ACGT":
        run = b * (max_homopolymer + 1)
        pos = window.find(run)
        while pos >= 0:
            if pos + len(run) > l_end and pos < r_start:
                return True
            pos = window.find(run, pos + 1)
    for m in FORBIDDEN_MOTIFS:
        pos = window.find(m)
        while pos >= 0:
            if pos + len(m) > l_end and pos < r_start:
                return True
            pos = window.find(m, pos + 1)
    return bool(seqtools.find_sites(window, ENZYMES))


def _pick_flank_gggs(
    pool: list[str],
    group_counts: Counter[str],
    left_ctx: str,
    right_ctx: str,
    rng: random.Random,
    *,
    exclude: str = "",
) -> str:
    # Deterministic least-used order within each shared-flank group (ties broken by rng)
    candidates = list(pool)
    rng.shuffle(candidates)
    candidates.sort(key=lambda seq: group_counts[seq])
    for max_hp in (4, 5, 6, 7, 8):
        for seq in candidates:
            if seq == exclude:
                continue
            if _creates_bad_motif(left_ctx, seq, right_ctx, max_homopolymer=max_hp):
                continue
            group_counts[seq] += 1
            return seq
    raise RuntimeError("No clean GGGS encoding available for flank context")


def _extract_flanks(
    hdr: str,
    nt: str,
    swaps: dict[str, dict[str, str]],
) -> tuple[str, str, bool, dict[str, str] | None]:
    arm_id, _ins_id, design_id, rung = hdr.split()[:4]
    kozak_pos = nt.find("GCCGCCACCATG")
    assert kozak_pos >= 0, f"{arm_id}: missing Kozak-ATG"
    cstart = kozak_pos + 9
    old_prot = qc.translate_insert(nt)
    cas_aa_idx = old_prot.find(CAS_OLD_AA)
    assert cas_aa_idx >= 0, f"{arm_id}: baseline cassette not found"
    cas_nt_start = cstart + 3 * cas_aa_idx
    cas_nt_end = cas_nt_start + 3 * len(CAS_OLD_AA)
    assert seqtools.translate(nt[cas_nt_start:cas_nt_end]) == CAS_OLD_AA

    prefix = nt[:cas_nt_start]
    suffix = nt[cas_nt_end:]
    if rung == "nterm" and design_id in swaps:
        sw = swaps[design_id]
        cut = int(sw["cut_native_sp_aa"])
        prefix = prefix[:cstart] + LEADER_NT + PLUS1_NT + prefix[cstart + 3 * cut :]
        return prefix, suffix, True, sw
    return prefix, suffix, False, None


def _build_arm(
    hdr: str,
    nt: str,
    crow: dict[str, str],
    *,
    cassette_name: str,
    cas_aa: str,
    n_ggggs: int,
    swaps: dict[str, dict[str, str]],
    delta_backbone: int,
    gggs_pool: list[str],
    left_counts: dict[str, Counter[str]],
    right_counts: dict[str, Counter[str]],
    used_mid_kmers: Counter[str],
    rng: random.Random,
) -> tuple[str, dict[str, str], dict[str, str], str, bool, int]:
    arm_id = hdr.split()[0]
    prefix, suffix, rescued, sw = _extract_flanks(hdr, nt, swaps)
    if rescued and sw is not None:
        cut = int(sw["cut_native_sp_aa"])
        crow["placement"] = "igk_swap"
        crow["reason"] = (
            f"l1-alt SignalP 6 igk_swap rescue (replaces 1-{cut} native SP; "
            f"prior GGGS-ALFA native SP {sw['native_gggs_pred']}@{sw['native_gggs_clv']} "
            f"p={sw['native_gggs_prob']} -> Igk SP@{sw['igk_clv']} p={sw['igk_prob']})"
        )

    left_key = prefix[-18:]
    right_key = suffix[:18]
    gggs1 = _pick_flank_gggs(gggs_pool, left_counts[left_key], prefix[-12:], ALFA1_NT[:12], rng)
    gggs2 = _pick_flank_gggs(
        gggs_pool, right_counts[right_key], ALFA2_NT[-12:], suffix[:12], rng, exclude=gggs1
    )
    base_cat = crow["synthesis_category"]
    mid, kmer_hits = _draw_mid_linker(n_ggggs, gggs1, gggs2, used_mid_kmers, rng)
    cas_nt = gggs1 + ALFA1_NT + mid + ALFA2_NT + gggs2
    new_nt = prefix + cas_nt + suffix
    cat = sc.category(sc.metrics(new_nt))
    if cat in ("High", "Not Accepted") and base_cat not in ("High", "Not Accepted"):
        low_gc_pool = [g for g in gggs_pool if (g.count("G") + g.count("C")) <= 7]
        for _ in range(12):
            alt_g1 = _pick_flank_gggs(
                low_gc_pool, left_counts[left_key], prefix[-12:], ALFA1_NT[:12], rng
            )
            alt_g2 = _pick_flank_gggs(
                low_gc_pool,
                right_counts[right_key],
                ALFA2_NT[-12:],
                suffix[:12],
                rng,
                exclude=alt_g1,
            )
            alt_mid, alt_hits = _draw_mid_linker(
                n_ggggs, alt_g1, alt_g2, used_mid_kmers, rng, max_gc=0.67
            )
            alt_cas = alt_g1 + ALFA1_NT + alt_mid + ALFA2_NT + alt_g2
            alt_nt = prefix + alt_cas + suffix
            alt_cat = sc.category(sc.metrics(alt_nt))
            if alt_cat not in ("High", "Not Accepted"):
                gggs1, gggs2 = alt_g1, alt_g2
                mid, kmer_hits, cas_nt, new_nt, cat = alt_mid, alt_hits, alt_cas, alt_nt, alt_cat
                break
    assert qc.wrapper_sites_only(new_nt), f"{arm_id}: Type IIS site remains"

    new_prot = qc.translate_insert(new_nt)
    assert cas_aa in new_prot, f"{arm_id}: new 2x ALFA cassette missing from translation"
    if rescued and sw is not None:
        assert new_prot.startswith(LEADER_AA + PLUS1_AA), f"{arm_id}: missing Igk+D"
        if cassette_name == "gggs_3x" and sw.get("igk_tagged_sha256"):
            got_sha = hashlib.sha256(new_prot.encode()).hexdigest()
            assert got_sha == sw["igk_tagged_sha256"], (
                f"{arm_id}: protein sha {got_sha} != SignalP-scored {sw['igk_tagged_sha256']}"
            )

    assert cat != "Not Accepted", f"{arm_id}: Twist Not Accepted under {cassette_name}"
    sha = hashlib.sha256(new_nt.encode("ascii")).hexdigest()
    crow.update(
        {
            "tagged_aa": str(len(new_prot)),
            "insert_nt": str(len(new_nt)),
            "vector_bp": str(len(new_nt) + delta_backbone),
            "synthesis_category": cat,
            "insert_sha256": sha,
            "tagged_protein_aa": new_prot,
            "insert_dna": new_nt,
            "l1_alt_cassette": cassette_name,
            "l1_alt_igk_rescued": "1" if rescued else "0",
            "l1_alt_seam_edit": "",
            "l1_alt_signalp6_clv": sw["igk_clv"] if (rescued and sw) else "",
            "l1_alt_signalp6_prob": sw["igk_prob"] if (rescued and sw) else "",
        }
    )
    enc_row = {
        "arm_id": arm_id,
        "cassette_name": cassette_name,
        "gggs1_nt": gggs1,
        "alfa1_nt": ALFA1_NT,
        "mid_nt": mid,
        "alfa2_nt": ALFA2_NT,
        "gggs2_nt": gggs2,
        "cassette_nt": cas_nt,
        "gc": f"{(cas_nt.count('G') + cas_nt.count('C')) / len(cas_nt):.4f}",
    }
    return new_nt, crow, enc_row, cat, rescued, kmer_hits


def build(cassette_name: str = DEFAULT_CASSETTE) -> tuple[str, str, str, dict]:
    assert seqtools.translate(ALFA1_NT) == ALFA_AA
    assert seqtools.translate(ALFA2_NT) == ALFA_AA
    assert not _has_bad_motif(ALFA1_NT) and not _has_bad_motif(ALFA2_NT)
    cas_aa = cassette_aa(cassette_name)
    n_ggggs = LINKER_REPEATS[cassette_name]

    base_summary = json.loads(
        (HERE / "synthesis_compliance_summary.json").read_text(encoding="utf-8")
    )
    base_fasta_key = base_summary["recoded_fasta"].removeprefix("processed://")
    base_records = _read_fasta_records(Path(s3.processed.download(base_fasta_key)))

    swaps: dict[str, dict[str, str]] = {}
    if SWAPS_TSV.exists():
        with SWAPS_TSV.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                swaps[r["design_id"]] = r

    base_catalog_by_arm: dict[str, dict[str, str]] = {}
    with gzip.open(
        HERE / "reviewer-package" / "l1_order_catalog.tsv.gz", "rt", encoding="utf-8"
    ) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        base_cols = list(rd.fieldnames or [])
        for r in rd:
            base_catalog_by_arm[r["arm_id"]] = r

    out_cols = [
        *base_cols,
        "l1_alt_cassette",
        "l1_alt_igk_rescued",
        "l1_alt_seam_edit",
        "l1_alt_signalp6_clv",
        "l1_alt_signalp6_prob",
    ]
    enc_cols = [
        "arm_id",
        "cassette_name",
        "gggs1_nt",
        "alfa1_nt",
        "mid_nt",
        "alfa2_nt",
        "gggs2_nt",
        "cassette_nt",
        "gc",
    ]
    cat_buf, enc_buf = io.StringIO(), io.StringIO()
    cat_writer = csv.DictWriter(cat_buf, out_cols, delimiter="\t", lineterminator="\n")
    enc_writer = csv.DictWriter(enc_buf, enc_cols, delimiter="\t", lineterminator="\n")
    cat_writer.writeheader()
    enc_writer.writeheader()

    gggs_pool = _clean_gggs_pool()
    left_counts: dict[str, Counter[str]] = defaultdict(Counter)
    right_counts: dict[str, Counter[str]] = defaultdict(Counter)
    used_mid_kmers: Counter[str] = Counter()
    rng = random.Random(DIVERSIFY_SEED)

    fasta_lines: list[str] = []
    cats: Counter[str] = Counter()
    igk_rescued = 0
    mid_kmer_hits = 0
    lengths: list[int] = []
    unique_cassettes: set[str] = set()
    unique_mids: set[str] = set()
    delta_backbone = 0

    for hdr, nt in base_records:
        arm_id = hdr.split()[0]
        crow = dict(base_catalog_by_arm[arm_id])
        if delta_backbone == 0:
            delta_backbone = int(crow["vector_bp"]) - int(crow["insert_nt"])
        new_nt, crow, enc_row, cat, rescued, hits = _build_arm(
            hdr,
            nt,
            crow,
            cassette_name=cassette_name,
            cas_aa=cas_aa,
            n_ggggs=n_ggggs,
            swaps=swaps,
            delta_backbone=delta_backbone,
            gggs_pool=gggs_pool,
            left_counts=left_counts,
            right_counts=right_counts,
            used_mid_kmers=used_mid_kmers,
            rng=rng,
        )
        cats[cat] += 1
        igk_rescued += int(rescued)
        mid_kmer_hits += hits
        lengths.append(len(new_nt))
        unique_cassettes.add(enc_row["cassette_nt"])
        unique_mids.add(enc_row["mid_nt"])
        cat_writer.writerow(crow)
        enc_writer.writerow(enc_row)
        fasta_lines.append(f">{hdr} l1-alt:{cassette_name}\n{new_nt}\n")

    fasta_text = "".join(fasta_lines)
    fasta_sha = hashlib.sha256(fasta_text.encode("ascii")).hexdigest()
    summary = {
        "library": "l1-alt",
        "cassette_name": cassette_name,
        "cassette_aa": cas_aa,
        "cassette_aa_len": len(cas_aa),
        "cassette_nt_len": 3 * len(cas_aa),
        "diversification_scheme": "fixed_alfa1_fixed_p003_alfa2_diversified_linkers",
        "alfa1_nt": ALFA1_NT,
        "alfa2_nt_p003": ALFA2_NT,
        "unique_cassette_encodings": len(unique_cassettes),
        "unique_mid_linkers": len(unique_mids),
        "mid_linker_shared_20mers": mid_kmer_hits,
        "gggs_clean_pool_size": len(gggs_pool),
        "base_order_fasta": base_summary["recoded_fasta"],
        "base_order_fasta_sha256": base_summary["recoded_fasta_sha256"],
        "inserts": len(base_records),
        "igk_swaps_rescued_for_2xalfa": igk_rescued,
        "seam_edits": 0,
        "insert_nt_range": [min(lengths), max(lengths)],
        "vector_bp_range": [min(lengths) + delta_backbone, max(lengths) + delta_backbone],
        "synthesis_category": dict(cats),
        "not_accepted": cats.get("Not Accepted", 0),
        "fasta_s3_uri": f"processed://{FASTA_S3_KEY}",
        "fasta_sha256": fasta_sha,
    }
    return fasta_text, cat_buf.getvalue(), enc_buf.getvalue(), summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cassette", choices=sorted(LINKER_REPEATS), default=DEFAULT_CASSETTE)
    ap.add_argument("--publish", action="store_true", help="upload recoded l1-alt FASTA to S3")
    ap.add_argument("--check", action="store_true", help="verify committed summary matches rebuild")
    args = ap.parse_args(argv)

    fasta_text, catalog_tsv, encodings_tsv, summary = build(args.cassette)
    if args.check:
        committed = json.loads(OUT_SUMMARY.read_text(encoding="utf-8"))
        assert committed == summary, "l1_alt_summary.json differs from rebuild"
        print(
            f"OK l1-alt ({args.cassette}): {summary['inserts']} inserts match summary ({summary['fasta_sha256'][:12]})"
        )
        return 0

    with gzip.GzipFile(OUT_CATALOG, "wb", mtime=0) as fh:
        fh.write(catalog_tsv.encode("utf-8"))
    OUT_ENCODINGS.write_text(encodings_tsv, encoding="utf-8")
    OUT_SUMMARY.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))

    if args.publish:
        tmp = HERE / "_l1_alt_order_inserts_recoded.fasta.tmp"
        try:
            tmp.write_text(fasta_text, encoding="utf-8")
            s3.processed.upload(tmp, FASTA_S3_KEY)
            print(
                f"published processed://{FASTA_S3_KEY} (sha256={summary['fasta_sha256'][:12]}...)"
            )
        finally:
            tmp.unlink(missing_ok=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
