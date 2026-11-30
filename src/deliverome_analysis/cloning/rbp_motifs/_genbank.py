"""GenBank plasmid map transcript extraction, feature classification, and screening."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, cast

from ._motifs import LTR_PAS_TO_CLEAVAGE, Hit, Region, scan

# Biopython SeqRecord / SeqFeature arguments below are typed Any: Bio annotates
# SeqFeature.location as Optional, but every feature parsed from a GenBank map has one, and
# narrowing it at each use would add checks this code has never needed.

#: Promoters that do not make the expression transcript in transduced cells: prokaryotic
#: and phage promoters, and RSV, which drives the genomic RNA in packaging cells.
NON_EXPRESSION_PROMOTERS = ("lac", "t3", "t7", "sp6", "ampr", "bla", "rsv", "cap binding")

#: Feature labels that annotate a sequencing or PCR primer rather than a construct element.
#: Kept out of region labelling so a hit is attributed to the element, not to "WPRE-R".
_ELEMENT_PRIMER = re.compile(r"handle|gap \+ rt|\brt\b|capture|cs1|o-\d+|jt_fw|revprimer", re.I)

#: Cloning scars and restriction-site annotations, matched before "site" or "array" so that
#: "AsiSI site, flanking the array" is a scar and not a tiled element.
_SCAR = re.compile(
    r"\b(esp3i|bsai|bbsi|asisi|pmei|asci|nhei|xhoi|sbfi|agei|xbai|bstbi|pmli|ecori|bamhi)\b"
    r"|\bmcs\b|junction|shuttle"
)


def classify(feature_type: str, label: str) -> str | None:
    """Region kind for a GenBank feature, or None to ignore the feature."""
    lab = label.lower()
    if feature_type in ("source", "rep_origin", "protein_bind"):
        return None
    if feature_type in ("primer_bind", "primer"):
        return "handle" if _ELEMENT_PRIMER.search(label) else None
    if feature_type in ("CDS", "sig_peptide", "mat_peptide") or lab == "stop":
        return "cds"
    if "kozak" in lab:
        return "kozak"
    if "stuffer" in lab or "dropout" in lab:
        return "dropout"
    if _SCAR.search(lab):
        return "scar"
    if re.search(r"\bsites? \d+ of \d+|scramble|target array|\bsites \[|\barray\b", lab):
        return "tiled"
    if _ELEMENT_PRIMER.search(label):
        return "handle"
    if "barcode" in lab or re.search(r"\bbc\b|-bc-|_bc\b", lab):
        return "barcode"
    if lab == "pad" or "spacer" in lab:
        return "spacer"
    if "ires" in lab:
        return "ires"
    if "wpre" in lab:
        return "wpre"
    if feature_type == "LTR" or "ltr" in lab:
        return "ltr"
    if feature_type == "intron" or "intron" in lab:
        return "intron"
    if feature_type == "exon":
        return "exon"
    if feature_type == "promoter" or "promoter" in lab or "enhancer" in lab:
        return "promoter"
    if feature_type == "polyA_signal" or "poly(a)" in lab:
        return "polyA"
    if feature_type in ("misc_RNA", "ncRNA") or "mir" in lab:
        return "miRNA"
    if feature_type == "misc_binding":
        return None
    return "element"


@dataclass
class TranscriptionUnit:
    name: str
    strand: int
    start: int  # plasmid coordinates, 0-based half-open, start < end
    end: int
    seq: str  # sense strand of the transcript
    regions: list[Region] = field(default_factory=list)
    expected_pas: list[int] = field(default_factory=list)

    def to_map(self, tx_pos: int) -> int:
        """1-based plasmid position of transcript position ``tx_pos`` (0-based)."""
        return self.start + tx_pos + 1 if self.strand == 1 else self.end - tx_pos


def _label(feature: Any) -> str:
    q = feature.qualifiers
    return cast(
        str, (q.get("label") or q.get("note") or q.get("gene") or q.get("product") or [""])[0]
    )


def _is_expression_promoter(feature: Any) -> bool:
    if feature.type != "promoter":
        return False
    lab = _label(feature).lower()
    return not any(k in lab for k in NON_EXPRESSION_PROMOTERS)


def transcription_units(record: Any) -> list[TranscriptionUnit]:
    """Pol II expression transcripts in a plasmid map.

    Forward: from the end of the first expression promoter inside the lentiviral cassette
    (or anywhere, without LTRs) to the cleavage site 25 nt past the 3' LTR's AATAAA (the R/U5
    boundary), or to the end of the next forward poly(A) signal. Reverse-strand promoters run
    to the next reverse poly(A) signal. Downstream promoters on the same strand nest inside
    the first transcript and are labelled as regions rather than given their own unit.
    """
    seq = str(record.seq).upper()
    feats = list(record.features)
    ltrs = sorted(
        (f for f in feats if f.type == "LTR" or "ltr" in _label(f).lower()),
        key=lambda f: int(f.location.start),
    )
    five_ltr_end = int(ltrs[0].location.end) if len(ltrs) >= 2 else 0
    three_ltr = ltrs[-1] if len(ltrs) >= 2 else None
    polyas = [f for f in feats if f.type == "polyA_signal"]
    promoters = sorted(
        (f for f in feats if _is_expression_promoter(f)), key=lambda f: int(f.location.start)
    )
    units: list[TranscriptionUnit] = []

    fwd = [
        p
        for p in promoters
        if p.location.strand == 1
        and int(p.location.start) >= five_ltr_end
        and (three_ltr is None or int(p.location.end) <= int(three_ltr.location.start))
    ]
    if fwd:
        p = fwd[0]
        start = int(p.location.end)
        expected: list[int] = []
        if three_ltr is not None:
            ls, le = int(three_ltr.location.start), int(three_ltr.location.end)
            pas = seq.rfind("AATAAA", ls, le)
            end = min(pas + LTR_PAS_TO_CLEAVAGE, le) if pas >= 0 else le
            if pas >= 0:
                expected.append(pas - start)
        else:
            down = sorted(
                (f for f in polyas if f.location.strand == 1 and int(f.location.start) >= start),
                key=lambda f: int(f.location.start),
            )
            end = int(down[0].location.end) if down else start
            pas = seq.find("AATAAA", int(down[0].location.start), end) if down else -1
            if pas >= 0:
                expected.append(pas - start)
        if end > start:
            units.append(_unit(record, seq, feats, f"{_label(p)} (+)", 1, start, end, expected))

    for p in (q for q in promoters if q.location.strand == -1):
        end = int(p.location.start)
        down = [f for f in polyas if f.location.strand == -1 and int(f.location.end) <= end]
        if not down:
            continue
        pa = max(down, key=lambda f: int(f.location.end))
        start = int(pa.location.start)
        # transcript coordinates run from the promoter end down to the poly(A) feature
        pas = seq.rfind("TTTATT", start, int(pa.location.end))
        expected = [end - (pas + 6)] if pas >= 0 else []
        units.append(_unit(record, seq, feats, f"{_label(p)} (-)", -1, start, end, expected))
    return units


def _unit(
    record: Any,
    seq: str,
    feats: list[Any],
    name: str,
    strand: int,
    start: int,
    end: int,
    expected: list[int],
) -> TranscriptionUnit:
    from deliverome_analysis.cloning.seqtools import reverse_complement

    sub = seq[start:end] if strand == 1 else reverse_complement(seq[start:end])
    tu = TranscriptionUnit(name, strand, start, end, sub, expected_pas=expected)
    cds_spans = []
    for f in feats:
        kind = classify(f.type, _label(f))
        if kind is None:
            continue
        fs, fe = int(f.location.start), int(f.location.end)
        if fe <= start or fs >= end:
            continue
        fs, fe = max(fs, start), min(fe, end)
        if strand == 1:
            ts, te = fs - start, fe - start
        else:
            ts, te = end - fe, end - fs
        tu.regions.append(Region(ts, te, _label(f), kind))
        if kind == "cds" and f.location.strand == strand:
            cds_spans.append((ts, te))
    # Unannotated stretches: 5'UTR before the first same-strand CDS, 3'UTR after the last.
    n = len(sub)
    first = min((s for s, _ in cds_spans), default=n)
    last = max((e for _, e in cds_spans), default=n)
    tu.regions.append(Region(0, first, "5'UTR (unannotated)", "5'UTR"))
    if last < n:
        tu.regions.append(Region(last, n, "3'UTR (unannotated)", "3'UTR"))
    if first < last:
        tu.regions.append(Region(first, last, "between CDSs (unannotated)", "intergenic"))
    # The broad unannotated spans must lose to any real feature: make them longest.
    tu.regions.sort(key=lambda r: r.end - r.start)
    return tu


@dataclass
class UnitHits:
    unit: TranscriptionUnit
    hits: list[Hit]


def screen_record(record: Any, **kwargs: Any) -> list[UnitHits]:
    """:func:`scan` every expression transcript in a Biopython GenBank record."""
    out = []
    for tu in transcription_units(record):
        out.append(UnitHits(tu, scan(tu.seq, tu.regions, expected_pas=tu.expected_pas, **kwargs)))
    return out


def screen_genbank(path: str | Path) -> list[UnitHits]:
    from Bio import SeqIO

    return screen_record(SeqIO.read(str(path), "genbank"))
