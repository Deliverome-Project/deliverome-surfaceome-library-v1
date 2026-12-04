"""Sequence-level pre-order plasmid checks (backbone, shuttle sites, ORF, barcode, proteoform)."""

from __future__ import annotations

from deliverome_analysis.cloning import seqtools
from deliverome_analysis.cloning.plasmid_qc._layout import (
    ASSEMBLY_ENZYMES,
    BARCODE_LEN,
    FWD_PRIMER,
    KOZAK,
    MAX_SHUTTLE_SCAR,
    P003_CASSETTE_NT,
    SHUTTLE_ENZYME,
    Finding,
    Spec,
    _circular_count,
    _circular_find,
    _common_prefix,
    _sites_circular,
    read_orf,
)


def check_backbone(seq: str, spec: Spec) -> Finding:
    """The vector is the destination backbone with the insert in its cloning site.

    The backbone reference is the EMPTY destination vector, which still carries its
    cloning stuffer (the AgeI/XbaI/AsiSI segment the insert replaces). So the finished
    vector is not "backbone plus insert": it is the backbone with one contiguous segment
    swapped out. Testing for the backbone as a substring, or for backbone length plus
    insert length, fails every correct plasmid -- both were tried before this.

    The test used here is the right one: remove the insert, and what is left must be the
    backbone with a single contiguous piece missing. The size of that piece is reported,
    because a sudden change in it means the cloning site moved.
    """
    if not spec.backbone:
        return Finding("backbone", True, "no backbone in spec — not checked", "warning")
    if not spec.designed_insert:
        return Finding(
            "backbone",
            True,
            "no designed insert, so the backbone cannot be isolated — not checked",
            "warning",
        )
    at = _circular_find(seq, spec.designed_insert)
    if at < 0:
        return Finding(
            "backbone",
            True,
            "insert not found, so the backbone cannot be isolated — see insert_matches_design",
            "warning",
        )

    doubled = seq + seq
    remainder = doubled[at + len(spec.designed_insert) : at + len(seq)]
    # Fast path: the remainder starts right after the insert, so in a correct plasmid its
    # opening bases sit in the backbone just after the cloning site. Anchoring there gives the
    # same arc as the general search below in a single comparison, which is what makes this
    # check affordable on a 3,000-insert pool. Any other layout falls back to the search.
    anchor = (spec.backbone + spec.backbone).find(remainder[:50]) if len(remainder) >= 50 else -1
    if anchor >= 0:
        i, j = 0, anchor % len(spec.backbone)
        n = _common_prefix(remainder, spec.backbone[j:] + spec.backbone[:j])
    if anchor < 0 or n < 100:
        n, i, j = seqtools.longest_shared_tract(remainder, spec.backbone)
    if n < 100:
        return Finding(
            "backbone", False, f"shares only {n} bp with the expected backbone — wrong backbone"
        )

    # Rotate both so the shared arc starts at zero, then the rest of the remainder must be
    # the backbone's tail; whatever the backbone has in between is the stuffer.
    rot_r = remainder[i:] + remainder[:i]
    rot_b = spec.backbone[j:] + spec.backbone[:j]
    # The remainder is arc + <shuttle scar> + tail, while the backbone is
    # arc + <stuffer> + tail. The scar is the Esp3I site and overhang flanking the insert;
    # they belong to neither the insert (which starts at the Kozak) nor the stuffer, so a
    # few bases between arc and tail are expected architecture, not a difference.
    tail = rot_r[n:]
    common = 0
    while common < min(len(tail), len(rot_b)) and tail[-1 - common] == rot_b[-1 - common]:
        common += 1
    scar = len(tail) - common
    stuffer = len(rot_b) - n - common
    covered = (n + common) / len(rot_r)
    if scar <= MAX_SHUTTLE_SCAR and covered >= 0.99:
        return Finding(
            "backbone",
            True,
            f"destination backbone, insert in the cloning site "
            f"(stuffer replaced: {stuffer} bp; shuttle scar: {scar} bp)",
        )
    return Finding(
        "backbone",
        False,
        f"backbone differs beyond the cloning site: {n} bp arc and {common} bp tail match "
        f"but {scar} bp between them is unaccounted for "
        f"({covered:.1%} of the non-insert sequence explained)",
    )


def check_shuttle_sites(seq: str) -> Finding:
    """Exactly two Esp3I sites, which are the shuttle handles the insert sits between.

    Intact is the requirement here, not absent: Esp3I is how the insert moves to another
    backbone. Any number other than two means the insert cannot be shuttled cleanly.
    """
    sites = _sites_circular(seq, [SHUTTLE_ENZYME])
    n = len({s[2] for s in sites})
    if n == 2:
        return Finding("esp3i_shuttle", True, "2 Esp3I sites, as expected")
    return Finding(
        "esp3i_shuttle",
        False,
        f"{n} Esp3I site(s); the shuttle needs exactly 2 flanking the insert",
    )


def check_domestication(seq: str, spec: Spec) -> Finding:
    """No BbsI or BsaI anywhere: either would cut during Golden Gate assembly."""
    region = spec.designed_insert or seq
    sites = seqtools.find_sites(region, list(ASSEMBLY_ENZYMES))
    if not sites:
        where = "insert" if spec.designed_insert else "whole plasmid"
        return Finding("golden_gate_domestication", True, f"no BbsI or BsaI in the {where}")
    return Finding(
        "golden_gate_domestication",
        False,
        f"{len(sites)} assembly-enzyme site(s) remain: {sites[:4]}",
    )


def check_insert_matches_design(seq: str, spec: Spec) -> Finding:
    """The map carries the CURRENT designed insert, byte for byte.

    This is the check that catches a stale map. A vector rebuilt from a superseded design
    file looks entirely well formed -- right backbone, right features, right length -- and
    differs only in the sequence nobody re-reads.
    """
    if not spec.designed_insert:
        return Finding("insert_matches_design", True, "no designed insert in spec", "warning")
    if _circular_find(seq, spec.designed_insert) >= 0:
        return Finding(
            "insert_matches_design",
            True,
            f"insert matches the design ({len(spec.designed_insert)} nt)",
        )
    shared = seqtools.longest_shared_tract(seq, spec.designed_insert)[0]
    return Finding(
        "insert_matches_design",
        False,
        f"insert differs from the current design; longest shared tract {shared} nt of "
        f"{len(spec.designed_insert)} — the map may have been built from a superseded file",
    )


def check_diversified_linker(seq: str, spec: Spec) -> Finding:
    """The cassette carries this construct's OWN encoding, not the shared reference.

    Hardened 2026-11-21: an issued encoding that IS p003's shared DNA used to pass (the check
    only asked that the spec's encoding be present), and so did an encoding found out of frame
    or twice. It now fails all three.
    """
    if not spec.cassette_nt:
        return Finding("diversified_linker", True, "no cassette in spec", "warning")
    if spec.cassette_nt == P003_CASSETTE_NT and not spec.reference_cassette_ok:
        return Finding(
            "diversified_linker",
            False,
            "the spec's encoding is p003's shared cassette DNA, not an issued per-construct one",
        )
    copies = _circular_count(seq, spec.cassette_nt)
    if copies == 0:
        return Finding(
            "diversified_linker", False, "this construct's issued cassette encoding is not present"
        )
    if copies > 1:
        return Finding(
            "diversified_linker", False, f"the issued encoding occurs {copies} times in the plasmid"
        )
    orf = read_orf(seq)
    if orf is not None:
        at = orf[1].find(spec.cassette_nt)
        if at < 0 or at % 3:
            return Finding(
                "diversified_linker",
                False,
                "the issued encoding is not in the ORF's reading frame",
            )
    peptide = spec.cassette_peptide or seqtools.translate(spec.cassette_nt)
    if seqtools.translate(spec.cassette_nt) != peptide:
        return Finding(
            "diversified_linker",
            False,
            "the issued encoding does not translate to the expected tag peptide",
        )
    return Finding(
        "diversified_linker",
        True,
        f"carries its own {len(spec.cassette_nt)} nt encoding of {peptide[:18]}…",
    )


def check_barcode(seq: str, spec: Spec) -> Finding:
    """The reserved barcode is present, the right length, and between its handles."""
    if not spec.barcode:
        return Finding("barcode", True, "no barcode in spec", "warning")
    if len(spec.barcode) != BARCODE_LEN:
        return Finding(
            "barcode", False, f"barcode is {len(spec.barcode)} nt, expected {BARCODE_LEN}"
        )
    flanked = FWD_PRIMER + spec.barcode + spec.after_barcode
    copies = _circular_count(seq, flanked)
    if copies > 1:
        return Finding("barcode", False, f"barcode slot occurs {copies} times; expected once")
    if copies == 1:
        if _circular_count(seq, FWD_PRIMER) != 1 or _circular_count(seq, spec.after_barcode) != 1:
            return Finding(
                "barcode", False, "a second copy of the 5' handle or RT site is in the plasmid"
            )
        return Finding("barcode", True, "reserved barcode present once, correctly flanked")
    if _circular_find(seq, spec.barcode) >= 0:
        return Finding(
            "barcode", False, "barcode present but not between the 5' handle and the RT site"
        )
    return Finding("barcode", False, "reserved barcode not found")


def check_proteoform(seq: str, spec: Spec) -> Finding:
    """With the tag removed, the ORF is one of the proteoforms we selected.

    Works at the PROTEIN level: the tag is located by its peptide, not by its nucleotide
    encoding, so a map whose cassette carries a different or undiversified encoding is
    still checked for the right proteoform rather than reporting that it cannot be read.
    Ordering an isoform the library did not select is invisible in a map and expensive
    downstream, because the tag site and every structural signal were computed against
    the selected form.
    """
    if not spec.proteoforms:
        return Finding("proteoform", True, "no proteoform in spec", "warning")
    start = _circular_find(seq, KOZAK)
    if start < 0:
        return Finding("proteoform", False, "no Kozak found, so cannot find the start codon")
    doubled = seq + seq
    i = start + len(KOZAK)
    protein = []
    while i < len(doubled) - 2:
        aa = seqtools.translate(doubled[i : i + 3])
        if aa == "*":
            break
        protein.append(aa)
        i += 3
    got = "".join(protein)

    tag = spec.cassette_peptide or (
        seqtools.translate(spec.cassette_nt) if spec.cassette_nt else None
    )
    if tag and tag in got:
        got = got.replace(tag, "", 1)
    elif tag:
        return Finding(
            "proteoform",
            False,
            f"the {len(tag)} aa tag peptide is not in the ORF, so the native sequence "
            "cannot be recovered",
        )

    for name, ref in spec.proteoforms.items():
        if got == ref:
            return Finding("proteoform", True, f"ORF matches the selected proteoform {name}")
    best = max(
        spec.proteoforms,
        key=lambda n: seqtools.longest_shared_tract(got, spec.proteoforms[n])[0],
    )
    return Finding(
        "proteoform",
        False,
        f"untagged ORF is {len(got)} aa and matches no selected proteoform; "
        f"closest is {best} at {len(spec.proteoforms[best])} aa",
    )


def check_membrane_anchor(seq: str, spec: Spec) -> Finding:
    """The encoded protein must have something holding it in the membrane.

    A construct whose protein has neither a transmembrane helix nor a GPI anchor is
    secreted, so no tag site on it can ever be displayed on a live cell. Every other check
    in this module tests DNA-level correctness -- sites, backbone, linkers, barcodes -- or
    proteoform identity. None of them asks whether the protein is a surface protein at all,
    and that is how MICA reached an order list: its L1 reference resolved to
    ``ENST00000449934``, a 332-aa form that has lost the transmembrane domain the 383-aa
    canonical carries, and DeepTMHMM labels it ``SP`` -- secreted. The proteoform checks
    passed, because the insert faithfully encoded the proteoform that was selected. The
    selection ladder answers "which proteoform is the main one", which is a different
    question from "can this proteoform be displayed".

    GPI counts as an anchor: 173 of the 174 zero-TM L1 members are GPI-anchored and are
    perfectly good surface proteins. Only the remaining case is a design error.
    """
    if not spec.topology:
        return Finding("membrane_anchor", True, "no topology in spec — not checked", "warning")
    tm_runs = sum(
        1
        for i, c in enumerate(spec.topology)
        if c == "M" and (i == 0 or spec.topology[i - 1] != "M")
    )
    if tm_runs:
        return Finding("membrane_anchor", True, f"{tm_runs} TM helix/helices")
    if spec.gpi_anchored:
        return Finding("membrane_anchor", True, "no TM helix, but GPI-anchored")
    if spec.gpi_anchored is None:
        return Finding(
            "membrane_anchor",
            False,
            "no TM helix and GPI status unknown — cannot confirm a membrane anchor",
            "warning",
        )
    return Finding(
        "membrane_anchor",
        False,
        "no TM helix and not GPI-anchored: this protein is secreted, so no tag site on "
        "it can be displayed on a live cell",
    )


def check_single_orf(seq: str, spec: Spec) -> Finding:
    """One continuous reading frame from the Kozak ATG to a single stop."""
    start = _circular_find(seq, KOZAK)
    if start < 0:
        return Finding("single_orf", False, "no Kozak found")
    doubled = seq + seq
    i = start + len(KOZAK)
    if doubled[i : i + 3] != "ATG":
        return Finding("single_orf", False, f"no ATG after the Kozak, found {doubled[i : i + 3]}")
    stops = 0
    while i < len(doubled) - 2:
        if seqtools.translate(doubled[i : i + 3]) == "*":
            stops += 1
            break
        i += 3
    if stops != 1:
        return Finding("single_orf", False, "no in-frame stop codon found")
    codons = (i - start - len(KOZAK)) // 3
    # Hardened 2026-11-21: a premature stop or a frameshift used to pass here, because any
    # in-frame stop counted. Every Deliverome insert ends its ORF on a stop followed by the
    # pad and the 5' handle, so when the plasmid has a handle the ORF must end right there.
    if _circular_find(seq, FWD_PRIMER) >= 0:
        after = doubled[i + 3 : i + 3 + len(spec.after_stop)]
        if after != spec.after_stop:
            return Finding(
                "single_orf",
                False,
                f"the ORF stops after {codons} codons but not at the pad + 5' handle: "
                "a premature stop or a frameshift",
            )
    if spec.designed_insert and _circular_find(seq, spec.designed_insert) >= 0:
        ins = _circular_find(seq, spec.designed_insert)
        end = (i + 3 - ins) % len(seq)
        if not 0 < end <= len(spec.designed_insert):
            return Finding("single_orf", False, "the ORF runs out of the designed insert")
    return Finding("single_orf", True, f"single ORF, {codons} codons, ending at the handle")
