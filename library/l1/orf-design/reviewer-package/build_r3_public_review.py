#!/usr/bin/env python3
"""Export sanitized public web-verified dossier review tables for the review repo and viewer.

Reads the local dossier review outputs (Pass 1 Claude Sonnet 5.5, Pass 2 Claude Opus 4.6,
and Claude Opus 5 Phase 1 head-to-head + Phase 2 unseen + Phase 3 Tier A finalization sweeps)
and writes ``r3_agent_review_public.tsv`` with scientific verdicts, rationales, citations,
and resolutions — excluding internal paths, commit hashes, PR numbers, and cost logs.
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
S4E9 = HERE.parent
REPO = S4E9.parents[2]
R3_DIR = REPO / "scratch" / "becca" / "agentic-tag-sites" / "runs" / "r3_dossier_review"
OPUS5_DIR = R3_DIR / "opus5_audit"
OUT = HERE / "r3_agent_review_public.tsv"

_INTERNAL_RE = re.compile(
    r"\bPR\s*#\d+\b|\bClaude Code session[^\n,;)]*|\bAntigravity session[^\n,;)]*|"
    + r"/"
    + r"Users/[^\s,;)]+|scratch/becca/[^\s,;)]+",
    re.IGNORECASE,
)

OPUS5_PHASES = (
    ("phase1_h2h_opus5", "opus5_h2h"),
    ("phase2_unseen_opus5", "opus5_unseen"),
    ("phase3_tierA_opus5", "opus5_tierA"),
    ("phase4_tier1_ext_opus5", "opus5_tier1_ext"),
)


def clean_text(s: str | None) -> str:
    if not s:
        return ""
    out = _INTERNAL_RE.sub("", str(s))
    return re.sub(r"\s+", " ", out).strip()


def _fmt_sources(val: object) -> str:
    if isinstance(val, list):
        return clean_text(" | ".join(str(x) for x in val if x))
    return clean_text(str(val) if val else "")


def _load_arm_meta() -> dict[str, dict[str, str]]:
    """Index current rung placement/residue metadata by arm_id for new Tier A rows."""
    meta: dict[str, dict[str, str]] = {}
    files = (
        ("constructs_l1_nterm.tsv", "nterm"),
        ("constructs_l1_cterm.tsv", "cterm"),
        ("constructs_l1_type3.tsv", "type3"),
        ("constructs_l1_multipass.tsv", "multipass"),
        ("constructs_l1_internal.tsv", "internal"),
    )
    for fname, rung in files:
        p = S4E9 / fname
        if not p.exists():
            continue
        with p.open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                aid = r.get("arm_id") or r.get("design_id") or ""
                if not aid:
                    continue
                meta[aid] = {
                    "gene_symbol": r.get("gene_symbol", ""),
                    "species": r.get("species", ""),
                    "rung": rung,
                    "placement": r.get("placement") or r.get("design") or r.get("arm") or rung,
                    "insert_after_residue": r.get("insert_after_residue")
                    or r.get("site_residue")
                    or r.get("insert_after")
                    or "",
                }
    return meta


def _load_base_rows() -> dict[tuple[str, str], dict[str, str]]:
    arms_p = R3_DIR / "r3_arm_reviews.tsv"
    cds_p = R3_DIR / "r3_cds_reviews.tsv"
    assert arms_p.exists() and cds_p.exists(), f"missing r3 review outputs in {R3_DIR}"
    with cds_p.open() as fh:
        cds_by_id = {r["design_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    rows: dict[tuple[str, str], dict[str, str]] = {}
    with arms_p.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            c = cds_by_id.get(r["design_id"], {})
            key = (r["design_id"], r["arm_id"])
            rows[key] = {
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
    return rows


def _overlay_opus5(
    rows: dict[tuple[str, str], dict[str, str]],
    arm_meta: dict[str, dict[str, str]],
) -> None:
    tier_manifest: dict[str, dict[str, str]] = {}
    mp = OPUS5_DIR / "tierA_manifest.tsv"
    if mp.exists():
        with mp.open() as fh:
            tier_manifest = {r["design_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for folder, pass_label in OPUS5_PHASES:
        d = OPUS5_DIR / folder
        if not d.exists():
            continue
        for jp in sorted(d.glob("*.json")):
            payload = json.loads(jp.read_text())
            resp = payload.get("response") or {}
            if not isinstance(resp, dict):
                continue
            did = payload.get("design_id") or resp.get("design_id") or jp.stem
            tm = tier_manifest.get(did, {})
            summary = clean_text(resp.get("member_summary"))
            pub_sites = clean_text(resp.get("published_tag_sites_found"))
            sources = _fmt_sources(resp.get("web_sources"))
            conf = clean_text(resp.get("confidence"))
            for ar in resp.get("arm_reviews") or []:
                aid = str(ar.get("arm_id") or "").strip()
                if not aid:
                    continue
                key = (did, aid)
                existing = rows.get(key)
                m = arm_meta.get(aid) or arm_meta.get(did) or {}
                verdict = clean_text(ar.get("verdict"))
                notes = clean_text(ar.get("hypothesis") or ar.get("notes"))
                rows[key] = {
                    "design_id": did,
                    "arm_id": aid,
                    "gene_symbol": (existing or {}).get("gene_symbol")
                    or payload.get("gene")
                    or tm.get("gene_symbol")
                    or m.get("gene_symbol", ""),
                    "species": (existing or {}).get("species")
                    or tm.get("species")
                    or m.get("species", ""),
                    "track": (existing or {}).get("track")
                    or payload.get("track")
                    or tm.get("track", ""),
                    "queue_tier": (existing or {}).get("queue_tier")
                    or payload.get("buckets")
                    or tm.get("buckets")
                    or pass_label,
                    "rung": (existing or {}).get("rung") or tm.get("rung") or m.get("rung", ""),
                    "reviewed_placement": (existing or {}).get("reviewed_placement")
                    or m.get("placement", ""),
                    "reviewed_insert_after_residue": (existing or {}).get(
                        "reviewed_insert_after_residue"
                    )
                    or m.get("insert_after_residue", ""),
                    "adjudicated_pass": pass_label,
                    "adjudicated_model": str(payload.get("model") or "claude-opus-5"),
                    "table_verdict": (existing or {}).get("table_verdict", ""),
                    "agent_verdict": verdict,
                    "final_verdict": verdict,
                    "verdict_source": pass_label,
                    "confidence": conf or (existing or {}).get("confidence", ""),
                    "driver": clean_text(ar.get("driver")),
                    "driver_residue": clean_text(ar.get("driver_residue")),
                    "distance": ""
                    if ar.get("distance") is None
                    else clean_text(str(ar.get("distance"))),
                    "evidence_tier": clean_text(ar.get("evidence_tier")),
                    "recommended_action": clean_text(ar.get("action")),
                    "rationale": notes,
                    "member_summary": summary,
                    "published_tag_sites_found": pub_sites,
                    "web_sources": sources or (existing or {}).get("web_sources", ""),
                }


def main() -> None:
    rows = _load_base_rows()
    _overlay_opus5(rows, _load_arm_meta())
    out_rows = sorted(rows.values(), key=lambda x: (x["design_id"], x["arm_id"]))
    cols = list(out_rows[0].keys())
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)
    n_cds = len({r["design_id"] for r in out_rows})
    n_o5 = len({r["design_id"] for r in out_rows if "opus-5" in r["adjudicated_model"]})
    print(
        f"Wrote {len(out_rows)} public arm rows across {n_cds} CDSs ({n_o5} Opus 5) to {OUT.name}"
    )


if __name__ == "__main__":
    main()
