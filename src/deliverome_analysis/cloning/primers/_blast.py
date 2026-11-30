"""NCBI BLAST specificity screening, genomic amplicon pairing, and CLI."""

from __future__ import annotations

import argparse
import itertools
import json
import re
import time
import urllib.parse
import urllib.request
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from deliverome_analysis.cloning.primers._context import (
    PairReport,
    check_pair,
    check_primer,
)
from deliverome_analysis.cloning.primers._thermo import NEB_PRODUCTS, _clean

# --------------------------------------------------------------------------- #
# BLAST
# --------------------------------------------------------------------------- #

BLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"


#: PDB-style accessions: ``9SYR_S2``, ``4V6X_BA``. These are structure entries,
#: and NCBI classifies a viral RNA inside a human ribosome complex under
#: taxid 9606 -- so an organism-restricted search still returns them. They are
#: not genomic sequence and cannot be a gDNA off-target.
_STRUCTURE_ACCESSION = re.compile(r"^[0-9][A-Za-z0-9]{3}_[A-Za-z0-9]{1,3}$")


def is_structure_entry(subject: str) -> bool:
    """Whether a BLAST subject is a PDB structure rather than a sequence record."""
    if not subject:
        return False
    accession = subject.split()[0]
    if _STRUCTURE_ACCESSION.match(accession):
        return True
    rest = subject[len(accession) :].strip()
    return rest.startswith("Chain ")


@dataclass
class BlastSummary:
    name: str
    length: int
    alignments: int
    full_length_hits: int  # sequence records only; structures excluded
    structure_hits: int  # PDB entries, reported separately
    best_three_prime_run: int  # sequence records only
    best_subject: str

    def primes_off_target(self, min_run: int = 17) -> bool:
        """Whether any hit anchors enough 3' sequence to plausibly prime."""
        return self.best_three_prime_run >= min_run


def blast_primers(
    primers: dict[str, str],
    entrez_query: str = "txid9606[ORGN]",
    database: str = "core_nt",
    hitlist_size: int = 100,
    timeout_s: int = 1800,
    poll_s: int = 20,
) -> tuple[str, str]:
    """Submit primers to NCBI BLAST. Returns ``(rid, text_report)``.

    Short primers need ``task=blastn`` with a small word size and a permissive
    E-value; megablast simply misses them. Defaults restrict to human, which is
    the relevant background when amplifying from a human cell line's gDNA.
    """
    query = "\n".join(f">{n}\n{_clean(s)}" for n, s in primers.items())
    params = {
        "CMD": "Put",
        "PROGRAM": "blastn",
        "MEGABLAST": "off",
        "DATABASE": database,
        "QUERY": query,
        "WORD_SIZE": "7",
        "EXPECT": "1000",
        "HITLIST_SIZE": str(hitlist_size),
        "FILTER": "F",
    }
    if entrez_query:
        params["ENTREZ_QUERY"] = entrez_query
    req = urllib.request.Request(BLAST_URL, data=urllib.parse.urlencode(params).encode())
    with urllib.request.urlopen(req, timeout=120) as fh:
        html = fh.read().decode("utf-8", "replace")
    match = re.search(r"RID = (\S+)", html)
    if not match:
        raise RuntimeError("NCBI did not return a RID; the submission was rejected")
    rid = match.group(1)

    deadline = time.time() + timeout_s
    while time.time() < deadline:
        time.sleep(poll_s)
        status_url = f"{BLAST_URL}?{urllib.parse.urlencode({'CMD': 'Get', 'FORMAT_OBJECT': 'SearchInfo', 'RID': rid})}"
        with urllib.request.urlopen(status_url, timeout=120) as fh:
            status = fh.read().decode("utf-8", "replace")
        if "Status=WAITING" in status:
            continue
        if "Status=READY" in status:
            break
        raise RuntimeError(f"BLAST {rid} failed: {status[:200]}")
    else:
        raise TimeoutError(f"BLAST {rid} did not finish within {timeout_s}s")

    fetch = {
        "CMD": "Get",
        "RID": rid,
        "FORMAT_TYPE": "Text",
        "ALIGNMENTS": str(hitlist_size),
        "DESCRIPTIONS": str(hitlist_size),
    }
    with urllib.request.urlopen(f"{BLAST_URL}?{urllib.parse.urlencode(fetch)}", timeout=600) as fh:
        return rid, fh.read().decode("utf-8", "replace")


def parse_blast_text(report: str) -> dict[str, list[dict[str, Any]]]:
    """Parse a BLAST text report into per-query alignment records.

    Kept separate from ``blast_primers`` so it can be tested on a fixture
    without a network round trip.
    """
    out: dict[str, list[dict[str, Any]]] = {}
    current: str | None = None
    subject = ""
    ident = ""
    lines = report.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("Query= "):
            current = line[len("Query= ") :].strip()
            out[current] = []
            subject = ""
        elif line.startswith(">"):
            subject = line[1:].strip()
        elif line.strip().startswith("Identities ="):
            ident = line.strip()
        elif line.startswith("Query ") and current is not None:
            parts = line.split()
            if len(parts) == 4 and parts[1].isdigit():
                qstart, qseq, qend = int(parts[1]), parts[2], int(parts[3])
                col = line.index(qseq)
                bars = lines[i + 1][col : col + len(qseq)] if i + 1 < len(lines) else ""
                # Subject coordinates are needed to pair hits into an amplicon.
                # On a Plus/Minus alignment send < sstart, which is how the
                # orientation is recovered.
                sline = lines[i + 2] if i + 2 < len(lines) else ""
                sparts = sline.split()
                has_coords = len(sparts) == 4 and sparts[1].isdigit() and sparts[3].isdigit()
                out[current].append(
                    {
                        "subject": subject,
                        "identities": ident,
                        "qstart": qstart,
                        "qend": qend,
                        "qseq": qseq,
                        "bars": bars,
                        "sstart": int(sparts[1]) if has_coords else None,
                        "send": int(sparts[3]) if has_coords else None,
                    }
                )
                i += 2
        i += 1
    return out


def three_prime_run(record: dict[str, Any], query_length: int) -> int:
    """Perfectly matched bases counting back from the primer's 3' end.

    Zero when the alignment stops short of the 3' terminus -- such a hit cannot
    be extended and so cannot prime, however high its identity.
    """
    if record["qend"] < query_length:
        return 0
    run = 0
    for q, b in zip(reversed(record["qseq"]), reversed(record["bars"]), strict=False):
        if q == "-":
            continue
        if b == "|":
            run += 1
        else:
            break
    return run


def summarise_blast(report: str, primers: dict[str, str]) -> list[BlastSummary]:
    """Reduce a BLAST report to what matters for priming, per primer."""
    parsed = parse_blast_text(report)
    out = []
    for name, seq in primers.items():
        qlen = len(_clean(seq))
        records = parsed.get(name, [])
        runs = [(three_prime_run(r, qlen), r) for r in records]
        runs = [(n, r) for n, r in runs if n > 0]
        structural = [(n, r) for n, r in runs if is_structure_entry(r["subject"])]
        sequence = [(n, r) for n, r in runs if not is_structure_entry(r["subject"])]
        sequence.sort(key=lambda t: -t[0])
        best_run, best_subject = (
            (sequence[0][0], sequence[0][1]["subject"]) if sequence else (0, "")
        )
        out.append(
            BlastSummary(
                name=name,
                length=qlen,
                alignments=len(records),
                full_length_hits=sum(1 for n, _ in sequence if n >= qlen),
                structure_hits=sum(1 for n, _ in structural if n >= qlen),
                best_three_prime_run=best_run,
                best_subject=best_subject[:100],
            )
        )
    return out


@dataclass
class GenomicAmplicon:
    """An off-target product a primer pair could make on a BLAST subject."""

    subject: str
    forward_primer: str
    reverse_primer: str
    start: int
    end: int
    length: int
    forward_3p_match: int
    reverse_3p_match: int

    @property
    def plausible(self) -> bool:
        """Both ends anchored enough 3' sequence to prime at high stringency."""
        return self.forward_3p_match >= 15 and self.reverse_3p_match >= 15


def genomic_amplicon_risk(
    report: str,
    primers: dict[str, str],
    max_length: int = 4000,
    min_three_prime: int = 12,
) -> list[GenomicAmplicon]:
    """Find off-target products, the way Primer-BLAST does.

    A single off-target primer site makes no product. A product needs a forward
    and a reverse site on the same subject, pointing at each other, close enough
    to amplify -- which is why a per-primer specificity table can look clean
    while the pair is not. This pairs up BLAST hits to catch that case.

    Only hits whose 3' end is anchored by at least ``min_three_prime`` matched
    bases are considered, since the rest cannot be extended.
    """
    parsed = parse_blast_text(report)
    # subject -> list of (primer_name, orientation, position, 3' run)
    by_subject: dict[str, list[tuple[str, str, int, int, int]]] = {}
    for name, seq in primers.items():
        qlen = len(_clean(seq))
        for record in parsed.get(name, []):
            run = three_prime_run(record, qlen)
            if run < min_three_prime:
                continue
            if is_structure_entry(record["subject"]):
                continue  # a PDB chain is not a genomic locus
            sstart, send = record.get("sstart"), record.get("send")
            if sstart is None or send is None:
                continue
            orientation = "+" if send >= sstart else "-"
            by_subject.setdefault(record["subject"], []).append(
                (name, orientation, sstart, send, run)
            )

    out: list[GenomicAmplicon] = []
    for subject, hits in by_subject.items():
        for (n1, o1, s1, e1, r1), (n2, o2, s2, e2, r2) in itertools.combinations(hits, 2):
            if n1 == n2 or o1 == o2:
                continue
            # The plus-strand hit must sit 5' of the minus-strand hit.
            plus = (n1, s1, e1, r1) if o1 == "+" else (n2, s2, e2, r2)
            minus = (n2, s2, e2, r2) if o1 == "+" else (n1, s1, e1, r1)
            start = min(plus[1], plus[2])
            end = max(minus[1], minus[2])
            length = end - start + 1
            if not 0 < length <= max_length:
                continue
            out.append(
                GenomicAmplicon(
                    subject=subject[:100],
                    forward_primer=plus[0],
                    reverse_primer=minus[0],
                    start=start,
                    end=end,
                    length=length,
                    forward_3p_match=plus[3],
                    reverse_3p_match=minus[3],
                )
            )
    return sorted(out, key=lambda a: -min(a.forward_3p_match, a.reverse_3p_match))


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #


def _format_pair(rep: PairReport) -> str:
    lines = []
    lines.append(
        f"{'':<10} {'sequence':<28} {'nt':>3} {'GC%':>6} {'Tm':>6} {'p3 Tm':>6} "
        f"{'hairpin':>8} {'selfdim':>9} {'dimer Tm':>9} {'3p end':>8}"
    )
    lines.append("-" * 105)
    for label, p in (("forward", rep.forward), ("reverse", rep.reverse)):
        dimer_tm = f"{p.self_dimer.tm:.0f}" if p.self_dimer.found else "-"
        lines.append(
            f"{label:<10} {p.sequence:<28} {p.length:>3} {p.gc_percent:>5.1f}% "
            f"{p.tm_c:>6.1f} {p.tm_primer3_c:>6.1f} {p.hairpin.dg:>8.2f} "
            f"{p.self_dimer.dg:>9.2f} {dimer_tm:>9} {p.self_end_stability.dg:>8.2f}"
        )
    lines.append("")
    ceiling = "  (NEB ceiling, not a match)" if rep.anneal_at_ceiling else ""
    lines.append(
        f"Tm difference {rep.tm_difference:.1f} degC    anneal {rep.anneal_c:.0f} degC{ceiling}"
    )
    lines.append(
        f"cross-dimer {rep.cross_dimer.dg:.2f} kcal/mol "
        f"(Tm {rep.cross_dimer.tm:.0f} degC), 3'-end {rep.cross_end_stability.dg:.2f}"
    )
    if rep.products:
        for start, end, length in rep.products:
            lines.append(f"product {start}..{end} = {length} bp")
    lines.append("")
    concerns = rep.concerns()
    if concerns:
        lines.append("Concerns:")
        lines.extend(f"  - {c}" for c in concerns)
    else:
        lines.append("No threshold tripped.")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m deliverome_analysis.primers",
        description="Check a primer or primer pair: Tm, dimers, template sites, BLAST.",
    )
    parser.add_argument("--fwd", required=True, help="forward primer sequence")
    parser.add_argument("--rev", help="reverse primer sequence")
    parser.add_argument("--template", type=Path, help="FASTA or GenBank file to map sites on")
    parser.add_argument("--linear", action="store_true", help="template is linear, not circular")
    parser.add_argument("--product", default="Q5", choices=sorted(NEB_PRODUCTS))
    parser.add_argument("--blast", action="store_true", help="also run NCBI BLAST (slow)")
    parser.add_argument("--entrez", default="txid9606[ORGN]", help="BLAST organism filter")
    parser.add_argument("--json", type=Path, help="write the full report as JSON")
    args = parser.parse_args(argv)

    template = None
    if args.template:
        from Bio import SeqIO

        fmt = "genbank" if args.template.suffix.lower() in {".gb", ".gbk"} else "fasta"
        template = str(SeqIO.read(args.template, fmt).seq).upper()

    if args.rev:
        rep = check_pair(args.fwd, args.rev, template, args.product, circular=not args.linear)
        print(_format_pair(rep))
        payload = rep.to_dict()
    else:
        p = check_primer(args.fwd, "primer", args.product, template, not args.linear)
        print(f"{p.sequence}  {p.length} nt  GC {p.gc_percent:.1f}%  Tm {p.tm_c:.1f} degC")
        for c in p.concerns() or ["No threshold tripped."]:
            print(f"  - {c}")
        payload = asdict(p)

    if args.blast:
        primers = {"fwd": args.fwd} | ({"rev": args.rev} if args.rev else {})
        rid, report = blast_primers(primers, entrez_query=args.entrez)
        print(f"\nBLAST {rid}")
        for s in summarise_blast(report, primers):
            verdict = "could prime" if s.primes_off_target() else "cannot prime"
            print(
                f"  {s.name}: {s.full_length_hits} full-length hits, "
                f"best 3' run {s.best_three_prime_run} nt -> {verdict}"
            )
            if s.best_subject:
                print(f"      {s.best_subject}")
        payload["blast"] = {
            "rid": rid,
            "summaries": [asdict(s) for s in summarise_blast(report, primers)],
        }

    if args.json:
        args.json.write_text(json.dumps(payload, indent=2, default=str))
        print(f"\nwrote {args.json}")
    return 0
