"""Ensembl REST CDS resolution, gene recoding/domestication, and seqtools CLI."""

from __future__ import annotations

import argparse
import json
import random
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import asdict, dataclass, field
from typing import Any, cast

from ._constants import (
    ENZYME_SITES,
    find_sites,
    gc_content,
    translate,
)
from ._domesticate import dnachisel_optimize, domesticate, generate_barcode

ENSEMBL_REST = "https://rest.ensembl.org"
USER_AGENT = "deliverome-analysis seqtools (research; https://github.com/Deliverome-Project)"


def _ensembl_request(path: str, params: dict[str, str], accept: str) -> str:
    """GET an Ensembl REST endpoint with 429/5xx retry + Retry-After handling."""
    url = f"{ENSEMBL_REST}{path}"
    if params:
        url = f"{url}?{urllib.parse.urlencode(params)}"
    retryable = {429, 500, 502, 503, 504}
    last_err: Exception | None = None
    for attempt in range(5):
        req = urllib.request.Request(url, headers={"Accept": accept, "User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                return cast(bytes, resp.read()).decode("utf-8")
        except urllib.error.HTTPError as err:
            last_err = err
            if err.code in retryable:
                wait = float(err.headers.get("Retry-After", 2**attempt))
                time.sleep(min(wait, 8.0))
                continue
            raise
        except urllib.error.URLError as err:
            last_err = err
            time.sleep(min(2**attempt, 8.0))
    raise RuntimeError(f"Ensembl REST request failed after retries: {url}") from last_err


@dataclass
class GeneRecord:
    """Stable-ID provenance for a resolved gene + its canonical transcript."""

    symbol: str
    ensembl_gene_id: str  # unversioned ENSG
    ensembl_gene_id_versioned: str
    ensembl_transcript_id: str  # canonical ENST (versioned)
    ensembl_protein_id: str | None
    assembly: str
    biotype: str


def resolve_gene(symbol: str, species: str = "homo_sapiens") -> GeneRecord:
    """Resolve a gene symbol to its ENSG + canonical transcript stable IDs."""
    payload = json.loads(
        _ensembl_request(
            f"/lookup/symbol/{species}/{symbol}",
            {"expand": "1"},
            accept="application/json",
        )
    )
    gene_id = payload["id"]
    version = payload.get("version")
    transcripts = payload.get("Transcript", [])
    canonical = next((t for t in transcripts if t.get("is_canonical")), None)
    if canonical is None:
        raise ValueError(f"No canonical transcript found for {symbol} ({gene_id})")
    enst = canonical["id"]
    if canonical.get("version") is not None:
        enst = f"{enst}.{canonical['version']}"
    translation = canonical.get("Translation") or {}
    return GeneRecord(
        symbol=symbol,
        ensembl_gene_id=gene_id,
        ensembl_gene_id_versioned=f"{gene_id}.{version}" if version is not None else gene_id,
        ensembl_transcript_id=enst,
        ensembl_protein_id=translation.get("id"),
        assembly=payload.get("assembly_name", "unknown"),
        biotype=canonical.get("biotype", "unknown"),
    )


def fetch_cds(transcript_id: str) -> str:
    """Fetch the CDS nucleotide sequence for an Ensembl transcript stable ID.

    The ``sequence/id`` endpoint rejects versioned IDs and always returns the
    current version, so any ``.N`` suffix is stripped before the request.
    """
    unversioned = transcript_id.split(".", 1)[0]
    fasta = _ensembl_request(
        f"/sequence/id/{unversioned}",
        {"type": "cds"},
        accept="text/x-fasta",
    )
    lines = [ln.strip() for ln in fasta.splitlines() if ln and not ln.startswith(">")]
    seq = "".join(lines).upper()
    if not seq or set(seq) - set("ACGTN"):
        raise ValueError(f"Unexpected CDS content for {transcript_id}")
    return seq


# --------------------------------------------------------------------------- #
# Orchestration
# --------------------------------------------------------------------------- #


@dataclass
class RecodeResult:
    """Everything a caller needs: stable IDs, sequences, and a change report."""

    gene: GeneRecord
    protein: str
    original_cds: str
    optimized_cds: str
    enzymes: list[str]
    sites_before: list[tuple[str, str, int]]
    sites_after: list[tuple[str, str, int]]
    gc_before: float
    gc_after: float
    warnings: list[str] = field(default_factory=list)
    method: str = "codon_optimized"  # or "domesticated" (see domesticate_gene)

    @property
    def ok(self) -> bool:
        """True when the protein is preserved and no forbidden sites remain."""
        return not self.sites_after and not self.warnings

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["gene"] = asdict(self.gene)
        d["ok"] = self.ok
        return d

    def fasta(self) -> str:
        header = (
            f">{self.gene.symbol}|{self.gene.ensembl_gene_id_versioned}|"
            f"{self.gene.ensembl_transcript_id}|{self.method}|"
            f"no_{'_'.join(self.enzymes)}"
        )
        return f"{header}\n{self.optimized_cds}\n"


def recode_gene(
    symbol: str,
    enzymes: list[str] | None = None,
    species: str = "homo_sapiens",
    seed: int | None = None,
) -> RecodeResult:
    """End-to-end: symbol -> stable IDs -> CDS -> DNA Chisel optimize + domesticate.

    ``seed`` seeds DNA Chisel's (numpy-backed) RNG for reproducible output —
    useful for tests; leave unset for normal use.
    """
    enzymes = enzymes or list(ENZYME_SITES)
    unknown = set(enzymes) - set(ENZYME_SITES)
    if unknown:
        raise ValueError(f"Unknown enzyme(s): {sorted(unknown)}. Known: {sorted(ENZYME_SITES)}")

    gene = resolve_gene(symbol, species=species)
    original_cds = fetch_cds(gene.ensembl_transcript_id)
    protein = translate(original_cds)

    optimized, warnings = dnachisel_optimize(original_cds, enzymes, seed=seed)

    # Correctness gate: the protein must be byte-for-byte identical. DNA
    # Chisel's EnforceTranslation constraint should already guarantee this;
    # treat any violation as a bug rather than trusting the library blindly.
    if translate(optimized) != protein:
        raise RuntimeError("BUG: codon optimization changed the protein sequence")

    return RecodeResult(
        gene=gene,
        protein=protein,
        original_cds=original_cds,
        optimized_cds=optimized,
        enzymes=enzymes,
        sites_before=find_sites(original_cds, enzymes),
        sites_after=find_sites(optimized, enzymes),
        gc_before=gc_content(original_cds),
        gc_after=gc_content(optimized),
        warnings=warnings,
    )


def domesticate_gene(
    symbol: str,
    enzymes: list[str] | None = None,
    species: str = "homo_sapiens",
    seed: int | None = None,
) -> RecodeResult:
    """End-to-end: symbol -> stable IDs -> native CDS -> minimal-edit domestication.

    Unlike :func:`recode_gene`, the native codon usage is left alone — this
    only removes restriction sites, via :func:`domesticate`, changing as few
    nucleotides as possible.
    """
    enzymes = enzymes or list(ENZYME_SITES)
    unknown = set(enzymes) - set(ENZYME_SITES)
    if unknown:
        raise ValueError(f"Unknown enzyme(s): {sorted(unknown)}. Known: {sorted(ENZYME_SITES)}")

    gene = resolve_gene(symbol, species=species)
    original_cds = fetch_cds(gene.ensembl_transcript_id)
    protein = translate(original_cds)

    domesticated, warnings = domesticate(
        original_cds, enzymes, preserve_translation=True, seed=seed
    )

    # Correctness gate: the protein must be byte-for-byte identical.
    if translate(domesticated) != protein:
        raise RuntimeError("BUG: domestication changed the protein sequence")

    return RecodeResult(
        gene=gene,
        protein=protein,
        original_cds=original_cds,
        optimized_cds=domesticated,
        enzymes=enzymes,
        sites_before=find_sites(original_cds, enzymes),
        sites_after=find_sites(domesticated, enzymes),
        gc_before=gc_content(original_cds),
        gc_after=gc_content(domesticated),
        warnings=warnings,
        method="domesticated",
    )


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="deliverome_analysis.seqtools",
        description="Gene-symbol codon recoding and constraint-based barcode generation.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    recode = subparsers.add_parser(
        "recode",
        help="Resolve a gene symbol to its Ensembl canonical CDS, codon-optimize it, "
        "and remove BbsI/Esp3I sites.",
    )
    recode.add_argument("symbol", help="Gene symbol, e.g. TF")
    recode.add_argument(
        "--enzymes",
        default="BbsI,Esp3I",
        help="Comma-separated enzymes to scrub (default: BbsI,Esp3I)",
    )
    recode.add_argument(
        "--species", default="homo_sapiens", help="Ensembl species (default: homo_sapiens)"
    )
    recode.add_argument("--output", help="Write optimized CDS FASTA to this path (default: stdout)")
    recode.add_argument(
        "--json", dest="json_path", help="Write the full report as JSON to this path"
    )

    domesticate_cmd = subparsers.add_parser(
        "domesticate",
        help="Resolve a gene symbol to its Ensembl canonical CDS and remove restriction "
        "sites with the fewest possible nucleotide changes (no codon optimization).",
    )
    domesticate_cmd.add_argument("symbol", help="Gene symbol, e.g. TF")
    domesticate_cmd.add_argument(
        "--enzymes",
        default="BbsI,Esp3I,BsaI",
        help="Comma-separated enzymes to scrub (default: BbsI,Esp3I,BsaI; "
        "Esp3I and BsmBI are the same recognition site)",
    )
    domesticate_cmd.add_argument(
        "--species", default="homo_sapiens", help="Ensembl species (default: homo_sapiens)"
    )
    domesticate_cmd.add_argument("--seed", type=int, help="Seed the RNG for reproducible output")
    domesticate_cmd.add_argument(
        "--output", help="Write domesticated CDS FASTA to this path (default: stdout)"
    )
    domesticate_cmd.add_argument(
        "--json", dest="json_path", help="Write the full report as JSON to this path"
    )

    barcode = subparsers.add_parser(
        "barcode",
        help="Generate a random DNA barcode meeting length/GC/homopolymer/enzyme constraints.",
    )
    barcode.add_argument(
        "--length", type=int, default=20, help="Barcode length in nt (default: 20)"
    )
    barcode.add_argument(
        "--gc-min", type=float, default=0.40, help="Minimum fraction GC, 0-1 (default: 0.40)"
    )
    barcode.add_argument(
        "--gc-max", type=float, default=0.60, help="Maximum fraction GC, 0-1 (default: 0.60)"
    )
    barcode.add_argument(
        "--max-homopolymer",
        type=int,
        default=2,
        help="Longest allowed run of an identical base (default: 2, i.e. no run of 3+)",
    )
    barcode.add_argument(
        "--enzymes",
        default="BbsI,Esp3I",
        help="Comma-separated enzyme sites to avoid (default: BbsI,Esp3I)",
    )
    barcode.add_argument(
        "--avoid-motifs",
        default="AATAAA",
        help="Comma-separated extra motifs to avoid (default: AATAAA, the polyA signal)",
    )
    barcode.add_argument(
        "--allow-atg-start",
        action="store_true",
        help="Allow the barcode to start with ATG (rejected by default)",
    )
    barcode.add_argument("--label", help="Free-text label recorded on the result, e.g. a gene name")
    barcode.add_argument("--seed", type=int, help="Seed the RNG for reproducible output")
    barcode.add_argument("--output", help="Write barcode FASTA to this path (default: stdout)")
    barcode.add_argument(
        "--json", dest="json_path", help="Write the full report as JSON to this path"
    )

    return parser


def _run_recode(args: argparse.Namespace) -> int:
    enzymes = [e.strip() for e in args.enzymes.split(",") if e.strip()]
    result = recode_gene(args.symbol, enzymes=enzymes, species=args.species)

    fasta = result.fasta()
    if args.output:
        with open(args.output, "w") as fh:
            fh.write(fasta)
    else:
        sys.stdout.write(fasta)

    if args.json_path:
        with open(args.json_path, "w") as fh:
            json.dump(result.to_dict(), fh, indent=2)

    g = result.gene
    print(
        f"\n{g.symbol}  {g.ensembl_gene_id_versioned}  {g.ensembl_transcript_id}"
        f"  ({g.assembly}, {g.biotype})",
        file=sys.stderr,
    )
    print(
        f"  protein: {len(result.protein)} aa | CDS: {len(result.optimized_cds)} nt | "
        f"GC {result.gc_before:.1%} -> {result.gc_after:.1%}",
        file=sys.stderr,
    )
    print(
        f"  sites removed: {len(result.sites_before)} -> {len(result.sites_after)} "
        f"({', '.join(enzymes)})",
        file=sys.stderr,
    )
    for w in result.warnings:
        print(f"  WARNING: {w}", file=sys.stderr)
    return 0 if result.ok else 1


def _run_domesticate(args: argparse.Namespace) -> int:
    enzymes = [e.strip() for e in args.enzymes.split(",") if e.strip()]
    result = domesticate_gene(args.symbol, enzymes=enzymes, species=args.species, seed=args.seed)

    fasta = result.fasta()
    if args.output:
        with open(args.output, "w") as fh:
            fh.write(fasta)
    else:
        sys.stdout.write(fasta)

    if args.json_path:
        with open(args.json_path, "w") as fh:
            json.dump(result.to_dict(), fh, indent=2)

    g = result.gene
    print(
        f"\n{g.symbol}  {g.ensembl_gene_id_versioned}  {g.ensembl_transcript_id}"
        f"  ({g.assembly}, {g.biotype})",
        file=sys.stderr,
    )
    n_changes = sum(
        1 for a, b in zip(result.original_cds, result.optimized_cds, strict=True) if a != b
    )
    print(
        f"  protein: {len(result.protein)} aa | CDS: {len(result.optimized_cds)} nt | "
        f"nucleotide changes: {n_changes} | GC {result.gc_before:.1%} -> {result.gc_after:.1%}",
        file=sys.stderr,
    )
    print(
        f"  sites removed: {len(result.sites_before)} -> {len(result.sites_after)} "
        f"({', '.join(enzymes)})",
        file=sys.stderr,
    )
    for w in result.warnings:
        print(f"  WARNING: {w}", file=sys.stderr)
    return 0 if result.ok else 1


def _run_barcode(args: argparse.Namespace) -> int:
    enzymes = [e.strip() for e in args.enzymes.split(",") if e.strip()]
    avoid_motifs = [m.strip() for m in args.avoid_motifs.split(",") if m.strip()]
    rng = random.Random(args.seed) if args.seed is not None else None

    result = generate_barcode(
        length=args.length,
        gc_min=args.gc_min,
        gc_max=args.gc_max,
        max_homopolymer=args.max_homopolymer,
        enzymes=enzymes,
        avoid_motifs=avoid_motifs,
        avoid_start_atg=not args.allow_atg_start,
        label=args.label,
        rng=rng,
    )

    fasta = result.fasta()
    if args.output:
        with open(args.output, "w") as fh:
            fh.write(fasta)
    else:
        sys.stdout.write(fasta)

    if args.json_path:
        with open(args.json_path, "w") as fh:
            json.dump(result.to_dict(), fh, indent=2)

    print(
        f"\nbarcode: {result.sequence}  ({result.length} nt, GC {result.gc_content:.1%}, "
        f"{result.attempts} attempt(s))",
        file=sys.stderr,
    )
    print(
        f"  constraints: GC [{args.gc_min:.0%}-{args.gc_max:.0%}], "
        f"max homopolymer {result.max_homopolymer}, avoiding {', '.join(result.enzymes)}"
        + (f" + {', '.join(result.avoid_motifs)}" if result.avoid_motifs else ""),
        file=sys.stderr,
    )
    return 0


def main(argv: list[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    if args.command == "recode":
        return _run_recode(args)
    if args.command == "domesticate":
        return _run_domesticate(args)
    if args.command == "barcode":
        return _run_barcode(args)
    raise AssertionError(f"unreachable: unknown command {args.command!r}")  # pragma: no cover
