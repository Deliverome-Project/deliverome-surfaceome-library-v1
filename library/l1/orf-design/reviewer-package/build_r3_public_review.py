#!/usr/bin/env python3
"""Export sanitized public r3 web-verified dossier review tables for the review repo and viewer.

Reads the local r3 dossier review outputs (Pass 1 Claude Sonnet 5.5 + Pass 2 Claude Opus 4.6)
and writes ``r3_agent_review_public.tsv`` with scientific verdicts, rationales, citations,
and pre-freeze-i5 resolutions — excluding internal paths, commit hashes, PR numbers, and cost logs.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
S4E9 = HERE.parent
REPO = S4E9.parents[2]
R3_DIR = REPO / "scratch" / "becca" / "agentic-tag-sites" / "runs" / "r3_dossier_review"
OUT = HERE / "r3_agent_review_public.tsv"

_INTERNAL_RE = re.compile(
    r"\bPR\s*#\d+\b|\bClaude Code session[^\n,;)]*|\bAntigravity session[^\n,;)]*|"
    + r"/"
    + r"Users/[^\s,;)]+|scratch/becca/[^\s,;)]+",
    re.IGNORECASE,
)


def clean_text(s: str | None) -> str:
    if not s:
        return ""
    out = _INTERNAL_RE.sub("", s)
    return re.sub(r"\s+", " ", out).strip()


def main() -> None:
    arms_p = R3_DIR / "r3_arm_reviews.tsv"
    cds_p = R3_DIR / "r3_cds_reviews.tsv"
    assert arms_p.exists() and cds_p.exists(), f"missing r3 review outputs in {R3_DIR}"

    with cds_p.open() as fh:
        cds_by_id = {r["design_id"]: r for r in csv.DictReader(fh, delimiter="\t")}

    out_rows: list[dict[str, str]] = []
    with arms_p.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            c = cds_by_id.get(r["design_id"], {})
            out_rows.append(
                {
                    "design_id": r["design_id"],
                    "arm_id": r["arm_id"],
                    "gene_symbol": r["gene_symbol"],
                    "species": r["species"],
                    "track": r["track"],
                    "queue_tier": r["queue_tier"],
                    "rung": r["rung"],
                    "reviewed_placement": r["placement"],
                    "reviewed_insert_after_residue": r["insert_after_residue"],
                    "adjudicated_pass": r["adjudicated_pass"],
                    "adjudicated_model": r["adjudicated_model"],
                    "table_verdict": r["table_verdict"],
                    "agent_verdict": r["agent_verdict"],
                    "final_verdict": r["final_verdict"],
                    "verdict_source": r["verdict_source"],
                    "confidence": r["confidence"],
                    "driver": r["driver"],
                    "driver_residue": r["driver_residue"],
                    "distance": r["distance"],
                    "evidence_tier": r["evidence_tier"],
                    "recommended_action": clean_text(r["action"]),
                    "rationale": clean_text(r["notes"]),
                    "member_summary": clean_text(c.get("member_summary", "")),
                    "published_tag_sites_found": clean_text(c.get("published_tag_sites_found", "")),
                    "web_sources": clean_text(r["web_sources"] or c.get("web_sources", "")),
                }
            )

    out_rows.sort(key=lambda x: (x["design_id"], x["arm_id"]))
    cols = list(out_rows[0].keys())
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)
    print(f"Wrote {len(out_rows)} public r3 arm review rows to {OUT.name}")


if __name__ == "__main__":
    main()
