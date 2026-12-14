"""Build the full plasmid sequence of every L1 order construct: p0076 + its insert.

The order catalog ships each insert as the synthesis fragment, still wrapped in its
Esp3I shuttle sites. This places every one of them in the ``p0076`` destination backbone
with ``assemble_vector.assemble`` and checks the result with ``assemble_vector.verify``,
so a full-vector record cannot disagree with the single-construct maps.

The wrapper is stripped back to the bare design first, and re-wrapping it must give back
the released insert byte for byte; the finished plasmid must contain that insert
verbatim, carry its barcode, and have exactly the catalog's ``vector_bp``. Any construct
that fails is reported and nothing is written.

Restriction-site warnings from ``verify`` (AgeI, XbaI or AscI no longer unique, AsiSI
contributed by the ORF) do not block: those sites are hand-cloning conveniences outside
the Golden Gate scheme. They are written to a TSV so nobody plans a digest on them blind.

Published as release ``full-vectors-<YYYY-MM-DD>`` (one GenBank map per recoded synthesis FASTA insert).

    uv run --locked python build_full_vectors.py --out-dir /tmp/l1-full-vectors
    uv run --locked python build_full_vectors.py --inserts l1_order_inserts_recoded.fasta \
        --out-dir /tmp/l1-full-vectors
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
from dataclasses import dataclass, field
from pathlib import Path

import l1_example_vector_maps as example_maps
from assemble_vector import BACKBONE_ID, assemble, verify
from Bio import SeqIO
from shuttle import DOWNSTREAM, UPSTREAM, add_shuttle

HERE = Path(__file__).parent
CATALOG = HERE / "reviewer-package" / "l1_order_catalog.tsv.gz"
#: Catalog ``placement`` -> the wording in each map's tagged-CDS label ("GENE (tagged, ...)").
#: Unlisted placements are used verbatim.
PLACEMENT_LABEL = {
    "N after SP": "N after signal peptide",
    "internal_loop": "internal loop",
    "multipass_igk_tag": "multipass, Igk leader + tag",
    "type3_igk_tag": "type III, Igk leader + tag",
    "type3_tag_alone": "type III, tag alone",
    "snorkel (TM module, then cassette)": "C-terminal snorkel",
}
MANIFEST_COLUMNS = (
    "plasmid_id",
    "arm_id",
    "insert_id",
    "gene_symbol",
    "rung",
    "plate",
    "well",
    "barcode",
    "insert_nt",
    "vector_bp",
    "vector_sha256",
)


@dataclass
class Built:
    """One verified plasmid: its record, sequence, catalog row and warnings."""

    arm_id: str
    record: object
    seq: str
    row: dict
    insert: str
    warnings: list[str] = field(default_factory=list)


def read_catalog(path: Path = CATALOG) -> dict[str, dict]:
    csv.field_size_limit(10**9)
    with gzip.open(path, "rt") as fh:
        return {r["arm_id"]: r for r in csv.DictReader(fh, delimiter="\t")}


def read_inserts(path: Path) -> dict[str, str]:
    """Released insert FASTA, keyed on the arm ID (first header word)."""
    out: dict[str, list[str]] = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        elif name:
            out[name].append(line.strip())
    return {k: "".join(v).upper() for k, v in out.items()}


def unwrap(insert: str) -> tuple[str, list[str]]:
    """The bare design inside a released, Esp3I-wrapped insert."""
    if not (insert.startswith(UPSTREAM) and insert.endswith(DOWNSTREAM)):
        return insert, ["released insert is not Esp3I-wrapped as expected"]
    bare = insert[len(UPSTREAM) : -len(DOWNSTREAM)]
    if add_shuttle(bare) != insert:
        return bare, ["re-wrapping the bare design does not give back the released insert"]
    return bare, []


def build_one(arm_id: str, insert: str, row: dict) -> tuple[Built | None, list[str]]:
    """(plasmid, problems). The plasmid is None whenever any problem is found."""
    insert = insert.upper()
    bare, problems = unwrap(insert)
    if row["barcode"].upper() not in insert:
        problems.append("barcode is not in the insert")
    record = assemble(arm_id, bare)
    verify_problems, warnings = verify(record, bare)
    problems += verify_problems
    seq = str(record.seq).upper()
    if insert not in seq:
        problems.append("the released insert is not present verbatim in the plasmid")
    if row.get("vector_bp") and int(row["vector_bp"]) != len(seq):
        problems.append(f"length {len(seq):,} != catalog vector_bp {row['vector_bp']}")
    if problems:
        return None, problems
    problems = annotate(record, row)
    if problems:
        return None, problems
    return Built(arm_id, record, seq, row, insert, warnings), []


def annotate(record, row: dict) -> list[str]:
    """Label the readout and add one translated CDS, exactly as the AXL example map does.

    The translated ORF must be the catalog's ``tagged_protein_aa``, and every readout
    element must extract its constant, abutting from the stop codon to CS1.
    """
    protein = row["tagged_protein_aa"].strip().rstrip("*")
    sha = hashlib.sha256(protein.encode()).hexdigest()
    gene = row["gene_symbol"]
    placement = PLACEMENT_LABEL.get(row["placement"], row["placement"])
    try:
        got = example_maps.refine(
            record, sha, row["barcode"].upper(), gene=gene,
            member=row["arm_id"], placement=placement,
        )  # fmt: skip
        if got != protein:
            return ["translated ORF is not the catalog's tagged protein"]
        example_maps.check(record, protein, row["barcode"].upper(), gene=gene)
    except (AssertionError, SystemExit, StopIteration) as exc:
        return [f"annotation check failed: {exc}"]
    return []


def build_all(inserts: dict[str, str], catalog: dict[str, dict]):
    """(built plasmids, {arm_id: problems}) for every insert, in input order."""
    built, failures = [], {}
    for arm_id, insert in inserts.items():
        if arm_id not in catalog:
            failures[arm_id] = ["arm is not in the order catalog"]
            continue
        plasmid, problems = build_one(arm_id, insert, catalog[arm_id])
        if problems:
            failures[arm_id] = problems
        else:
            built.append(plasmid)
    return built, failures


def header(p: Built) -> str:
    r = p.row
    return (
        f">{BACKBONE_ID}_{p.arm_id} {len(p.seq)} bp circular | {r['gene_symbol']} "
        f"{r['rung']} | insert {r['insert_id']} | plate {r['plate']} {r['well']} | "
        f"barcode {r['barcode']}"
    )


def write_outputs(built: list[Built], out: Path) -> None:
    (out / "genbank").mkdir(parents=True, exist_ok=True)
    with open(out / "l1_order_full_vectors.fasta", "w") as fa:
        for p in built:
            body = "\n".join(p.seq[i : i + 60] for i in range(0, len(p.seq), 60))
            fa.write(f"{header(p)}\n{body}\n")
            p.record.description = (
                f"{BACKBONE_ID} + {p.arm_id} ({p.row['gene_symbol']} {p.row['rung']})"
            )
            SeqIO.write(p.record, out / "genbank" / f"{BACKBONE_ID}_{p.arm_id}.gb", "genbank")
    with open(out / "l1_order_full_vectors_manifest.tsv", "w") as fh:
        fh.write("\t".join(MANIFEST_COLUMNS) + "\n")
        for p in built:
            r = p.row
            fields = (
                f"{BACKBONE_ID}_{p.arm_id}", p.arm_id, r["insert_id"], r["gene_symbol"],
                r["rung"], r["plate"], r["well"], r["barcode"], len(p.insert), len(p.seq),
                hashlib.sha256(p.seq.encode()).hexdigest(),
            )  # fmt: skip
            fh.write("\t".join(map(str, fields)) + "\n")
    with open(out / "l1_order_full_vectors_site_warnings.tsv", "w") as fh:
        fh.write("arm_id\twarning\n")
        for p in built:
            for w in p.warnings:
                fh.write(f"{p.arm_id}\t{w}\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--catalog", type=Path, default=CATALOG)
    ap.add_argument(
        "--inserts",
        type=Path,
        help="released insert FASTA; default is the catalog's insert_dna column",
    )
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args(argv)

    catalog = read_catalog(args.catalog)
    if args.inserts:
        inserts = read_inserts(args.inserts)
    else:
        inserts = {arm: r["insert_dna"].upper() for arm, r in catalog.items()}
    built, failures = build_all(inserts, catalog)
    for arm_id, problems in failures.items():
        print(f"  FAIL  {arm_id}: {'; '.join(problems)}")
    if failures:
        raise SystemExit(f"{len(failures)} of {len(inserts)} failed verification; nothing written")

    out = args.out_dir.expanduser()
    write_outputs(built, out)
    n_warn = sum(bool(p.warnings) for p in built)
    print(f"built and verified {len(built):,} plasmids in {BACKBONE_ID}")
    print(f"  {n_warn:,} carry a non-blocking restriction-site warning")
    print(f"  wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
