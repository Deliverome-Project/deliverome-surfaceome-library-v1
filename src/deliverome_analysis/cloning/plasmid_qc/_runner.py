"""GenBank annotation/RBP checks, plasmid check runner, report formatter, and CLI."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any

from deliverome_analysis.cloning.plasmid_qc._checks_cassette import (
    check_backbone_features,
    check_cassette_placement,
    check_extra_type_iis,
    check_linkers_not_shared,
    check_shuttle_digest,
    check_tag_codons,
    check_type_iis_junctions,
)
from deliverome_analysis.cloning.plasmid_qc._checks_sequence import (
    check_backbone,
    check_barcode,
    check_diversified_linker,
    check_domestication,
    check_insert_matches_design,
    check_membrane_anchor,
    check_proteoform,
    check_shuttle_sites,
    check_single_orf,
)
from deliverome_analysis.cloning.plasmid_qc._layout import (
    KOZAK,
    REQUIRED_FEATURES,
    Finding,
    Spec,
)


def check_annotations(record: Any, spec: Spec) -> list[Finding]:  # a Bio SeqRecord
    """The GenBank features exist AND describe what is actually at those coordinates.

    Presence alone is weak: coordinates copied from an earlier build still carry the right
    labels while pointing at the wrong bases. So each of the three features whose content
    is known independently -- the Kozak, the tag cassette and the barcode -- is read back
    out of the sequence at its own annotated span and compared.
    """
    seq = str(record.seq).upper()
    labels: dict[str, tuple[int, int]] = {}
    for feat in record.features:
        for label in feat.qualifiers.get("label", []):
            labels.setdefault(label, (int(feat.location.start), int(feat.location.end)))

    out: list[Finding] = []
    missing = [lab for lab in REQUIRED_FEATURES if lab not in labels]
    out.append(
        Finding(
            "annotation_present",
            not missing,
            "all required features annotated"
            if not missing
            else f"{len(missing)} feature(s) missing: {missing}",
        )
    )

    expected: list[tuple[str, str | None]] = [
        ("Kozak (AgeI-XbaI)", KOZAK),
        ("barcode", spec.barcode),
        ("ALFA/SpyTag cassette", spec.cassette_nt),
    ]
    wrong = []
    for label, want in expected:
        if not want or label not in labels:
            continue
        lo, hi = labels[label]
        got = seq[lo:hi]
        if got != want:
            wrong.append(
                f"{label}: annotated {hi - lo} nt do not match the expected {len(want)} nt"
            )
    out.append(
        Finding(
            "annotation_matches_sequence",
            not wrong,
            "annotated spans contain what their labels claim" if not wrong else "; ".join(wrong),
        )
    )
    return out


def check_genbank(path: Path, spec: Spec) -> list[Finding]:
    """Every sequence check, plus the annotation checks a GenBank file makes possible."""
    from Bio import SeqIO

    record = SeqIO.read(str(path), "genbank")
    return (
        check_plasmid(str(record.seq), spec)
        + check_annotations(record, spec)
        + [check_rbp_motifs(record)]
    )


def check_rbp_motifs(record: Any) -> Finding:  # a Bio SeqRecord
    """No RNA-binding-protein motif flagged in designed transcript sequence.

    Pumilio PREs, ARE nonamers, CPEs, cryptic poly(A) signals, near-consensus splice sites,
    TGTA/ATTTA clusters and any motif tiled in identical copies, in a UTR, barcode, handle,
    spacer, tiled element or scar of an expression transcript (see
    :mod:`deliverome_analysis.rbp_motifs`). The miR-L no-target arms reached the bench with
    four PREs tiled in their 3'UTR because nothing looked. Hits inside natural elements
    (CDS, IRES, WPRE, LTR) are not this check's business.
    """
    from deliverome_analysis.cloning import rbp_motifs

    units = rbp_motifs.screen_record(record)
    if not units:
        return Finding("rbp_motifs", True, "no expression transcript found to screen", "warning")
    bad = [
        f"{h.motif} {h.match} at {u.unit.to_map(h.start)} in {h.region_kind} '{h.region}' "
        f"({h.reason})"
        for u in units
        for h in u.hits
        if h.blocking
    ]
    if bad:
        return Finding("rbp_motifs", False, "; ".join(bad))
    n = sum(len(u.hits) for u in units)
    return Finding(
        "rbp_motifs", True, f"{len(units)} transcript(s), {n} motif hits, none in designed sequence"
    )


# Callable[..., Finding]: check_shuttle_sites takes (seq) and the rest (seq, spec);
# check_plasmid dispatches on identity.
CHECKS: tuple[Callable[..., Finding], ...] = (
    check_backbone,
    check_shuttle_sites,
    check_domestication,
    check_insert_matches_design,
    check_diversified_linker,
    check_barcode,
    check_proteoform,
    check_membrane_anchor,
    check_single_orf,
    check_cassette_placement,
    check_tag_codons,
    check_linkers_not_shared,
    check_type_iis_junctions,
    check_shuttle_digest,
    check_backbone_features,
    check_extra_type_iis,
)


def check_plasmid(seq: str, spec: Spec) -> list[Finding]:
    """Run every check. Order-blocking failures are the ones with ``severity='error'``."""
    seq = seq.upper().replace("\n", "")
    out: list[Finding] = []
    for fn in CHECKS:
        try:
            out.append(fn(seq) if fn is check_shuttle_sites else fn(seq, spec))
        except Exception as exc:  # a check that crashes is a failure, not a pass
            # every entry of CHECKS is a def; Callable[..., Finding] just cannot say so
            name = fn.__name__  # ty: ignore[missing-union-attribute]
            out.append(Finding(name, False, f"check raised {type(exc).__name__}: {exc}"))
    return out


def read_genbank_sequence(path: Path) -> str:
    """Sequence from a GenBank file, without requiring the record to be well annotated."""
    from Bio import SeqIO

    return str(SeqIO.read(str(path), "genbank").seq).upper()


def format_report(plasmid: str, findings: list[Finding]) -> str:
    lines = [f"{plasmid}:"]
    for f in findings:
        mark = "ok  " if f.ok else ("WARN" if f.severity == "warning" else "FAIL")
        lines.append(f"  [{mark}] {f.check:<26} {f.detail}")
    bad = [f for f in findings if not f.ok and f.severity == "error"]
    lines.append(
        f"  {len(findings) - len(bad)}/{len(findings)} checks passed"
        + ("" if not bad else f" — {len(bad)} blocking")
    )
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("genbank", type=Path)
    ap.add_argument("--spec", type=Path, required=True)
    args = ap.parse_args(argv)

    spec = Spec.from_json(args.spec)
    findings = check_genbank(args.genbank, spec)
    print(format_report(spec.plasmid, findings))
    return 1 if any(not f.ok and f.severity == "error" for f in findings) else 0
