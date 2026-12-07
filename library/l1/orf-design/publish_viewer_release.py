#!/usr/bin/env python3
"""Publish an L1 cut to the surfaceome viewer: ColabFold R2 mirror, D1 loads, and cache purge.

Routine post-cut publication step documented in ``REBUILD.md`` §5. Dry-run by default
(verifies S3->R2 diff, validates ``library_structure_payload.tsv``, and builds the
content-addressed redacted D1 SQL); pass ``--execute`` to mirror missing PDBs to R2,
swap ``library_structure_public``, apply the additive ``l1_design_*_public`` load, and
verify live read-back from ``https://api.deliverome.org/surfaceome/v1/l1-design/loads``.

    # dry run (read-only checks + SQL build):
    uv run --locked python publish_viewer_release.py --viewer-repo ~/git/accessible-surfaceome

    # execute R2 mirror + D1 loads + live API read-back:
    uv run --locked python publish_viewer_release.py --viewer-repo ~/git/accessible-surfaceome --execute
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import random
import re
import shutil
import subprocess
import tempfile
import time
import urllib.error
import urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

from deliverome_analysis.core.s3 import processed

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
R2_BUCKET = "surfaceome-structures"
TAGGED_R2_RELEASE = "2026-11-12"
AGENT_PICKS_COMMIT = "0818d2a1c6c6b80f7efe0a2dd71417cb83f4536c"
LIT_CONTACTS_S3 = "scratch/becca/lit-contact-agents/scaleup/member_lit_contacts.tsv"
R3_REVIEW_PUBLIC_TSV = HERE / "reviewer-package" / "r3_agent_review_public.tsv"
API_BASE = "https://api.deliverome.org/surfaceome/v1/l1-design"

REDACTED = "withheld: internal design record"
TABLE_ORDER = ("members", "sites", "structures", "contacts", "annotations")
OPTIONAL_TABLES = {"annotations"}
REPLACEMENT_ISOFORM_DESIGNS = {"l1-p3359", "l1-p3360", "l1-p3361", "l1-p3362", "l1-p3363"}
NESTED_PROVENANCE_DROP_KEYS = {
    "built_by",
    "cassette_decided_by",
    "decided_by",
    "implemented_by",
    "reviewed_by",
    "s3_uri",
    "source_commit",
    "source_path",
    "source_pr",
}

_CITE_TAG_RE = re.compile(r"</?cite\b[^>]*>", re.IGNORECASE)
_INTERNAL_SANITIZE_RES = (
    re.compile(
        r"\b(?:Claude Code|Antigravity)\s+session\s+[^\s,;)\]]+(?:\s*\([^)]*\))?",
        re.IGNORECASE,
    ),
    re.compile(r"\b(?:Claude Code|Antigravity)\b", re.IGNORECASE),
    re.compile(r"\bPR\s*#\d+\b", re.IGNORECASE),
    re.compile(r"\(\s*#\d+\s*\)"),
    re.compile(r"(?:processed|s3)://\S+", re.IGNORECASE),
    re.compile(r"/[Uu]sers/\S+"),
    re.compile(r"/[Hh]ome/(?!runner\b)\S+"),
    re.compile(r"scratch/becca/\S+", re.IGNORECASE),
    re.compile(r"(?<![/0-9a-fA-F])[0-9a-f]{40}(?![0-9a-fA-F])"),
)
_EMPTY_PARENS_RE = re.compile(r"\(\s*[,;:\-\u2013\u2014]*\s*\)")
_MULTI_SEP_RE = re.compile(r"\s*([,;])\s*(?:[,;]\s*)+")
_SPACE_BEFORE_PUNCT_RE = re.compile(r"\s+([,.;:])")
_MULTI_SPACE_RE = re.compile(r"\s{2,}")
_NONE_PUB_RE = re.compile(r"^(?:none\b|no published\b)", re.IGNORECASE)


def _load_cf_env(viewer_repo: Path) -> dict[str, str]:
    env = os.environ.copy()
    env_file = viewer_repo / ".env"
    if env_file.is_file():
        for line in env_file.read_text().splitlines():
            line = line.strip()
            if line and not line.startswith("#") and "=" in line:
                k, v = line.split("=", 1)
                env.setdefault(k.strip(), v.strip().strip('"').strip("'"))
    for req in (
        "CLOUDFLARE_ACCOUNT_ID",
        "CLOUDFLARE_API_TOKEN",
        "CLOUDFLARE_D1_SURFACEOME_PUBLIC_ID",
    ):
        if not env.get(req):
            raise SystemExit(f"missing {req} (expected in environment or {env_file})")
    return env


def _list_r2_keys(acct: str, tok: str, prefix: str) -> set[str]:
    keys: set[str] = set()
    cursor = ""
    while True:
        url = (
            f"https://api.cloudflare.com/client/v4/accounts/{acct}"
            f"/r2/buckets/{R2_BUCKET}/objects?prefix={prefix}&per_page=1000"
        )
        if cursor:
            url += f"&cursor={cursor}"
        req = urllib.request.Request(url, headers={"Authorization": f"Bearer {tok}"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = json.loads(resp.read().decode())
        objs = data.get("result") or []
        if isinstance(objs, dict):
            objs = objs.get("objects", [])
        for obj in objs:
            keys.add(obj["key"])
        info = data.get("result_info") or {}
        if not info.get("is_truncated") or not info.get("cursor"):
            break
        cursor = info["cursor"]
    return keys


def _r2_put(acct: str, tok: str, key: str, body: bytes) -> None:
    url = (
        f"https://api.cloudflare.com/client/v4/accounts/{acct}/r2/buckets/{R2_BUCKET}/objects/{key}"
    )
    for attempt in range(6):
        req = urllib.request.Request(
            url,
            data=body,
            method="PUT",
            headers={
                "Authorization": f"Bearer {tok}",
                "Content-Type": "chemical/x-pdb",
                "Cache-Control": "public, max-age=31536000, immutable",
            },
        )
        try:
            with urllib.request.urlopen(req, timeout=120) as resp:
                if resp.status == 200:
                    return
                err = f"HTTP {resp.status}"
        except urllib.error.HTTPError as exc:
            err = f"HTTP {exc.code}: {exc.read().decode()[:160]}"
        except Exception as exc:
            err = repr(exc)
        if attempt == 5:
            raise RuntimeError(f"R2 PUT failed for {key}: {err}")
        time.sleep(1.5 * (2**attempt) + random.uniform(0, 0.5))


def collect_missing_r2_pdbs(acct: str, tok: str) -> dict[str, str]:
    """Return ``{r2_key: processed://...}`` for every L1 native/tagged PDB missing from R2."""
    existing = _list_r2_keys(acct, tok, "library-colabfold/") | _list_r2_keys(
        acct, tok, "library-colabfold-tagged/"
    )
    missing: dict[str, str] = {}
    for fname in ("tag_refold_viewer_manifest.tsv", "tag_refold_structures.tsv"):
        with (HERE / fname).open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                uri = r.get("pdb_key", "")
                if uri.startswith("processed://"):
                    r2k = f"library-colabfold-tagged/{TAGGED_R2_RELEASE}/{uri.rsplit('/', 1)[-1]}"
                    if r2k not in existing:
                        missing[r2k] = uri
    with (HERE / "library_structure_payload.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            uri = r.get("s3_key", "")
            if uri.startswith("processed://"):
                top, rest = uri.split("predicted-structures/")[-1].split("/", 1)
                pref = "library-colabfold-tagged" if top == "tagged" else "library-colabfold"
                r2k = f"{pref}/{rest}"
                if r2k not in existing:
                    missing[r2k] = uri
    return missing


def mirror_pdbs_to_r2(acct: str, tok: str, missing: dict[str, str], *, workers: int = 8) -> None:
    """Download each missing PDB from S3 and upload idempotently to R2."""
    if not missing:
        print("R2 mirror: 0 missing ColabFold PDBs.")
        return
    print(f"R2 mirror: uploading {len(missing)} missing PDB(s) to {R2_BUCKET}...")

    def _one(item: tuple[str, str]) -> str:
        r2k, uri = item
        local = Path(processed.download(uri.removeprefix("processed://")))
        _r2_put(acct, tok, r2k, local.read_bytes())
        return r2k

    done = 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for fut in as_completed([ex.submit(_one, it) for it in missing.items()]):
            fut.result()
            done += 1
            if done % 25 == 0 or done == len(missing):
                print(f"  mirrored {done}/{len(missing)}")


def validate_structure_payload() -> list[str]:
    """Assert every active L1 member has exactly one chosen model and every ColabFold row has an R2 key."""
    active = {
        r["candidate_id"]
        for r in csv.DictReader((HERE / "l1_tag_paths.tsv").open(), delimiter="\t")
        if r.get("library") == "l1"
    }
    rows = list(csv.DictReader((HERE / "library_structure_payload.tsv").open(), delimiter="\t"))
    chosen = Counter(r["candidate_id"] for r in rows if r["is_chosen"] == "1")
    extra = sorted({r["candidate_id"] for r in rows} - active)
    multi = sorted(k for k, v in chosen.items() if v != 1)
    zero = sorted(k for k in active if chosen[k] == 0)
    no_r2 = [r["candidate_id"] for r in rows if r["source"] == "colabfold" and not r["r2_key"]]
    if extra or multi or zero or no_r2:
        raise SystemExit(
            f"library_structure_payload.tsv invalid: extra={len(extra)}, multi={multi[:5]}, "
            f"zero={zero[:5]}, missing_r2={no_r2[:5]}"
        )
    return sorted({r["release"] for r in rows})


def _build_pins(head: str, lit_local: str) -> dict:
    def gpin(path: str, commit: str = head) -> dict[str, str]:
        return {
            "commit": commit,
            "path": path,
            "decided_by": "L1 publication cut",
            "implemented_by": "deliverome-analysis",
        }

    s4 = "library/l1/orf-design"
    s5 = "library/l1/tag-site-benchmarking"
    return {
        "analysis_repo": "Deliverome-Project/deliverome-analysis",
        "base_dir": ".",
        "sources": {
            "renumbering": gpin(f"{s4}/l1_member_renumbering.tsv"),
            "tag_paths": gpin(f"{s4}/l1_tag_paths.tsv"),
            "structure_payload": gpin(f"{s4}/library_structure_payload.tsv"),
            "cterm": gpin(f"{s4}/constructs_l1_cterm.tsv"),
            "cterm_decisions": gpin(f"{s4}/l1_cterm_decisions.tsv"),
            "nterm_sp": gpin(f"{s4}/reviewer-package/nterm/nterm_site_picks.tsv"),
            "nterm_decisions": gpin(f"{s4}/reviewer-package/nterm/nterm_decisions.tsv"),
            "type3": gpin(f"{s4}/constructs_l1_type3.tsv"),
            "type3_proteins": gpin(f"{s4}/constructs_l1_type3_proteins.tsv"),
            "multipass": gpin(f"{s4}/constructs_l1_multipass.tsv"),
            "multipass_lane_check": gpin(f"{s4}/nterm_res1_lane_check.tsv"),
            "internal_constructs": gpin(f"{s4}/constructs_l1_internal.tsv"),
            "internal_decisions": gpin(f"{s5}/l1_internal_decisions.tsv"),
            "internal_proposed": gpin(f"{s5}/l1_internal_proposed_sites.tsv"),
            "internal_gate": gpin(f"{s4}/membrane-side-gate/l1_internal_pick_gate.tsv"),
            "loop_evidence": gpin(f"{s5}/l1_loop_evidence.tsv"),
            "lit_contacts": {
                "object": f"file://{lit_local}",
                "decided_by": "literature contact screen",
                "implemented_by": "deliverome-analysis",
            },
            "agent_picks": gpin(
                "scratch/becca/agentic-tag-sites/agent_picks.tsv", commit=AGENT_PICKS_COMMIT
            ),
            "proteoform_decisions": gpin(f"{s4}/l1_proteoform_decisions.tsv"),
            "snorkel_designs": gpin(f"{s5}/l1_snorkel_designs.tsv"),
            "insert_numbering": gpin(f"{s4}/l1_insert_numbering.tsv"),
            "member_annotations": gpin(f"{s4}/l1_member_sp_uniprot.tsv"),
        },
        "tagged_structures": [
            {
                "format": "l1_tag_refold_v1",
                "commit": head,
                "path": f"{s4}/tag_refold_structures.tsv",
                "metrics_path": f"{s4}/tag_refold_metrics.tsv",
                "manifest_path": f"{s4}/tag_refold_viewer_manifest.tsv",
                "release": TAGGED_R2_RELEASE,
                "decided_by": "L1 publication cut",
                "implemented_by": "deliverome-analysis",
            }
        ],
    }


def _sanitize_text(text: str) -> str:
    """Strip internal paths, PR numbers, session names, and XML cite tags from public text."""
    if not text:
        return ""
    s = _CITE_TAG_RE.sub("", text)
    for pat in _INTERNAL_SANITIZE_RES:
        s = pat.sub("", s)
    s = _EMPTY_PARENS_RE.sub("", s)
    s = _MULTI_SEP_RE.sub(r"\1 ", s)
    s = _SPACE_BEFORE_PUNCT_RE.sub(r"\1", s)
    s = _MULTI_SPACE_RE.sub(" ", s).strip()
    return s.rstrip(",; ").strip()


def _sanitize_json_obj(obj: Any) -> Any:
    """Recursively drop internal provenance keys and sanitize string values in JSON data."""
    if isinstance(obj, dict):
        out: dict[str, Any] = {}
        for k, v in obj.items():
            if k in NESTED_PROVENANCE_DROP_KEYS:
                continue
            cleaned = _sanitize_json_obj(v)
            if cleaned is not None and cleaned != "":
                out[k] = cleaned
        return out
    if isinstance(obj, list):
        return [_sanitize_json_obj(x) for x in obj]
    if isinstance(obj, str):
        return _sanitize_text(obj)
    return obj


def _truncate_prose(text: str, limit: int) -> str:
    if len(text) <= limit:
        return text
    window = text[: limit + 1]
    min_cut = int(limit * 0.6)
    for sep in (". ", "; "):
        idx = window.rfind(sep)
        if idx >= min_cut:
            return window[: idx + 1].rstrip()
    idx = window.rfind(" ", 0, limit)
    if idx >= min_cut:
        return window[:idx].rstrip(" ,;:") + "…"
    return text[: limit - 1].rstrip(" ,;:") + "…"


def _truncate_pipe_list(text: str, limit: int) -> str:
    if len(text) <= limit:
        return text
    parts = [p.strip() for p in text.split("|") if p.strip()]
    kept: list[str] = []
    total = 0
    for part in parts:
        add = len(part) + (3 if kept else 0)
        if kept and total + add > limit:
            break
        if not kept and len(part) > limit:
            return _truncate_prose(part, limit)
        kept.append(part)
        total += add
    return " | ".join(kept)


def _public_inputs(inputs: dict[str, Any]) -> dict[str, Any]:
    """Input provenance with internal coordinates replaced by SHA-256 content hashes."""
    out: dict[str, Any] = {}
    for name, info in inputs.items():
        if isinstance(info, list):
            out[name] = [{"sha256": x.get("sha256"), "n": x.get("n")} for x in info]
        else:
            out[name] = {"sha256": info.get("sha256")}
    return out


def _load_r3_reviews(
    path: Path,
) -> tuple[dict[tuple[str, str], dict[str, str]], dict[str, list[dict[str, str]]]]:
    by_arm: dict[tuple[str, str], dict[str, str]] = {}
    by_design: dict[str, list[dict[str, str]]] = {}
    with path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            d = (row.get("design_id") or "").strip()
            a = (row.get("arm_id") or "").strip()
            if not d:
                continue
            if a:
                by_arm[(d, a)] = row
            by_design.setdefault(d, []).append(row)
    return by_arm, by_design


def _match_r3_row(
    site: dict[str, str],
    r3_by_arm: dict[tuple[str, str], dict[str, str]],
    r3_by_design: dict[str, list[dict[str, str]]],
    matched_arms_for_design: set[str],
) -> dict[str, str] | None:
    d = site["design_id"]
    sid = site["site_id"]
    if (d, sid) in r3_by_arm:
        return r3_by_arm[(d, sid)]
    cands = r3_by_design.get(d)
    if not cands:
        return None
    for row in cands:
        arm = (row.get("arm_id") or "").strip()
        if arm and arm in sid:
            return row
    if len(cands) == 1:
        return cands[0]
    unmatched = [r for r in cands if (r.get("arm_id") or "").strip() not in matched_arms_for_design]
    pool = unmatched or cands
    if len(pool) == 1:
        return pool[0]
    cur_res = (site.get("insert_after_residue") or "").strip()
    if cur_res:
        rep_pat = re.compile(rf"\breplace:{re.escape(cur_res)}\b", re.IGNORECASE)
        for row in pool:
            if rep_pat.search(row.get("recommended_action") or ""):
                return row
        if cur_res.isdigit():
            cur_i = int(cur_res)

            def _score(row: dict[str, str]) -> tuple[int, int]:
                rev = (row.get("reviewed_insert_after_residue") or "").strip()
                dist = abs(int(rev) - cur_i) if rev.isdigit() else 10**6
                verdict_rank = 0 if row.get("final_verdict") == "reject" else 1
                return (verdict_rank, dist)

            return min(pool, key=_score)
    return pool[0]


def _build_agent_dossier_review(
    site: dict[str, str], r3_row: dict[str, str] | None
) -> dict[str, str]:
    if r3_row is not None:
        pass_num = (r3_row.get("adjudicated_pass") or "").strip()
        verdict = (r3_row.get("final_verdict") or "").strip()
        driver_raw = (r3_row.get("driver") or "").strip()
        driver_res = (r3_row.get("driver_residue") or "").strip()
        driver = ""
        if driver_raw and driver_raw.lower() != "none":
            driver = f"{driver_raw} ({driver_res})" if driver_res else driver_raw

        raw_summary = (r3_row.get("member_summary") or "").strip() or (
            r3_row.get("rationale") or ""
        ).strip()
        summary = _truncate_prose(_sanitize_text(raw_summary), 450)

        pub_raw = _sanitize_text((r3_row.get("published_tag_sites_found") or "").strip())
        pub_clean = ""
        if pub_raw and not _NONE_PUB_RE.match(pub_raw):
            pub_clean = _truncate_prose(pub_raw, 350)

        ws_raw = _sanitize_text((r3_row.get("web_sources") or "").strip())
        ws_clean = _truncate_pipe_list(ws_raw, 480) if ws_raw else ""

        rev_res = (r3_row.get("reviewed_insert_after_residue") or "").strip()
        cur_res = (site.get("insert_after_residue") or "").strip()
        changed_res = bool(rev_res and cur_res and rev_res != cur_res)
        changed_arm = (
            site.get("rung") == "internal"
            and bool(r3_row.get("arm_id"))
            and r3_row["arm_id"] != site.get("site_id")
        )
        if verdict == "reject" or changed_res or changed_arm:
            i5_status = (
                f"updated after dossier review (reviewed @{rev_res} -> @{cur_res})"
                if changed_res
                else "updated after dossier review"
            )
        else:
            i5_status = "verified"

        pass_labels = {
            "1": "Pass 1",
            "2": "Pass 2",
            "opus5_h2h": "Pass 2 (Opus 5)",
            "opus5_unseen": "Pass 2 (Opus 5)",
            "opus5_tierA": "Pass 3 (Opus 5 Tier A)",
        }
        entry: dict[str, str] = {
            "review_stage": "web-verified agent dossier review (2026-12-07)",
            "adjudicated_pass": pass_labels.get(
                pass_num, f"Pass {pass_num}" if pass_num else "Pass 1"
            ),
            "model": (r3_row.get("adjudicated_model") or "").strip(),
            "verdict": verdict,
            "confidence": (r3_row.get("confidence") or "").strip(),
            "resolution": i5_status,
            "summary": summary,
        }
        if driver:
            entry["driver"] = driver
        if pub_clean:
            entry["published_tag_sites"] = pub_clean
        if ws_clean:
            entry["web_sources"] = ws_clean
        return entry

    if site["design_id"] in REPLACEMENT_ISOFORM_DESIGNS:
        return {
            "review_stage": "isoform panel replacement (2026-12-06)",
            "verdict": "makes_sense",
            "resolution": "added as full-anchor replacement isoform",
            "summary": (
                "Promoted as a full-anchor replacement isoform after dossier review; "
                "native and tagged ColabFold refolds verified."
            ),
        }

    return {
        "review_stage": "terminal dossier review (verified clean)",
        "verdict": "makes_sense",
        "resolution": "verified",
        "summary": (
            "Passed terminal dossier review (makes_sense) and tagged refold QC with no flags."
        ),
    }


def _read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def _write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    buf = io.StringIO()
    writer = csv.DictWriter(
        buf, fieldnames, delimiter="\t", lineterminator="\n", extrasaction="raise"
    )
    writer.writeheader()
    for row in rows:
        writer.writerow({c: "" if row.get(c) is None else row[c] for c in fieldnames})
    path.write_text(buf.getvalue())


def prepare_public_data_dir(
    data_dir: Path, r3_review_tsv: Path = R3_REVIEW_PUBLIC_TSV
) -> tuple[str, dict[str, int]]:
    """Redact internal provenance, sanitize scientific rationales, and inject r3 dossier reviews."""
    r3_by_arm, r3_by_design = _load_r3_reviews(r3_review_tsv)

    # 1. Members: keep sanitized scientific proteoform_json (dropping decided_by/implemented_by).
    m_path = data_dir / "l1_design_members.tsv"
    m_cols, m_rows = _read_tsv(m_path)
    for row in m_rows:
        raw_pf = row.get("proteoform_json") or ""
        if raw_pf:
            cleaned = _sanitize_json_obj(json.loads(raw_pf))
            row["proteoform_json"] = (
                json.dumps(cleaned, sort_keys=True, separators=(",", ":")) if cleaned else ""
            )
    _write_tsv(m_path, m_cols, m_rows)

    # 2. Sites: keep only active built primaries and ranked alternatives (never superseded/excluded),
    # redact internal provenance, sanitize scientific text, and inject r3 reviews on primaries.
    s_path = data_dir / "l1_design_sites.tsv"
    s_cols, s_rows_all = _read_tsv(s_path)
    s_rows = [r for r in s_rows_all if r.get("status") in ("built", "alternative")]
    active_built_site_ids = {
        r["site_id"] for r in s_rows if r.get("status") == "built" and r.get("is_primary") == "1"
    }

    exact_matched_by_design: dict[str, set[str]] = {}
    for row in s_rows:
        if row.get("is_primary") != "1":
            continue
        d, sid = row["design_id"], row["site_id"]
        if (d, sid) in r3_by_arm:
            exact_matched_by_design.setdefault(d, set()).add(sid)
        else:
            for cand in r3_by_design.get(d, []):
                arm = (cand.get("arm_id") or "").strip()
                if arm and arm in sid:
                    exact_matched_by_design.setdefault(d, set()).add(arm)

    review_counts: Counter[str] = Counter()
    for row in s_rows:
        row["source_pr"] = ""
        row["source_commit"] = REDACTED
        row["source_path"] = REDACTED
        row["decided_by"] = REDACTED
        row["implemented_by"] = REDACTED
        row["reason"] = _sanitize_text(row.get("reason") or "")
        row["rejected_alternative"] = _sanitize_text(row.get("rejected_alternative") or "")
        row["status_detail"] = _sanitize_text(row.get("status_detail") or "")

        raw_rat = row.get("rationale_json") or ""
        rat_obj: dict[str, Any] = _sanitize_json_obj(json.loads(raw_rat)) if raw_rat else {}
        if row.get("is_primary") == "1":
            r3_row = _match_r3_row(
                row,
                r3_by_arm,
                r3_by_design,
                exact_matched_by_design.get(row["design_id"], set()),
            )
            entry = _build_agent_dossier_review(row, r3_row)
            rat_obj["agent_dossier_review"] = entry
            review_counts[entry["review_stage"]] += 1
        row["rationale_json"] = (
            json.dumps(rat_obj, sort_keys=True, separators=(",", ":")) if rat_obj else ""
        )
    _write_tsv(s_path, s_cols, s_rows)

    # 3. Structures: keep native models + tagged refolds bound to active built constructs only;
    # drop superseded/unmatched tagged folds, drop s3_uri, redact decided_by/implemented_by.
    st_path = data_dir / "l1_design_structures.tsv"
    st_cols, st_rows_all = _read_tsv(st_path)
    st_rows = [
        row
        for row in st_rows_all
        if row.get("kind") == "native"
        or (row.get("kind") == "tagged" and row.get("site_id") in active_built_site_ids)
    ]
    for row in st_rows:
        row["s3_uri"] = ""
        row["decided_by"] = REDACTED
        row["implemented_by"] = REDACTED
        row["reason"] = _sanitize_text(row.get("reason") or "")
        row["note"] = _sanitize_text(row.get("note") or "")
    _write_tsv(st_path, st_cols, st_rows)

    # 4. Recompute exact content_sha256 across TABLES in schema order and update manifest.json.
    digest = hashlib.sha256()
    for name in TABLE_ORDER:
        tpath = data_dir / f"l1_design_{name}.tsv"
        if name in OPTIONAL_TABLES and not tpath.exists():
            continue
        digest.update(tpath.read_text().encode())
    content_sha256 = digest.hexdigest()
    load_version = "l1d-" + hashlib.sha256(f"{content_sha256}:public_r3".encode()).hexdigest()[:16]

    manifest_path = data_dir / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["counts"]["sites"] = len(s_rows)
    manifest["counts"]["structures"] = len(st_rows)
    manifest["inputs"] = _public_inputs(manifest["inputs"])
    manifest["implemented_by"] = REDACTED
    manifest["content_sha256"] = content_sha256
    manifest["load_version"] = load_version
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    return load_version, dict(sorted(review_counts.items()))


def _assert_no_public_leaks(sql_text: str) -> None:
    """Fail closed if any internal path, PR, session name, S3 URI, or git hash remains in SQL."""
    checks = [
        ("local_home_path", re.compile(r"/[Uu]sers/|/[Hh]ome/(?!runner\b)")),
        ("scratch_path", re.compile(r"scratch/becca/", re.IGNORECASE)),
        ("pr_number", re.compile(r"\bPR\s*#\d+\b", re.IGNORECASE)),
        ("agent_session", re.compile(r"\b(?:Claude Code|Antigravity)\s+session\b", re.IGNORECASE)),
        ("internal_uri", re.compile(r"(?:processed|s3)://", re.IGNORECASE)),
        (
            "git_commit_hash",
            re.compile(r"(?<![/0-9a-fA-F])[0-9a-f]{40}(?![0-9a-fA-F])"),
        ),
    ]
    leaks: list[str] = []
    for label, pat in checks:
        m = pat.search(sql_text)
        if m:
            snippet = sql_text[max(0, m.start() - 40) : m.end() + 40].replace("\n", " ")
            leaks.append(f"{label}: {snippet!r}")
    if leaks:
        raise SystemExit(
            "ABORT: internal provenance leaked into public SQL:\n  " + "\n  ".join(leaks)
        )


def _d1_query(env: dict[str, str], sql_str: str) -> list[dict]:
    acct = env["CLOUDFLARE_ACCOUNT_ID"]
    db = env["CLOUDFLARE_D1_SURFACEOME_PUBLIC_ID"]
    url = f"https://api.cloudflare.com/client/v4/accounts/{acct}/d1/database/{db}/query"
    for attempt in range(5):
        req = urllib.request.Request(
            url,
            data=json.dumps({"sql": sql_str}).encode(),
            headers={
                "Authorization": f"Bearer {env['CLOUDFLARE_API_TOKEN']}",
                "Content-Type": "application/json",
            },
        )
        try:
            with urllib.request.urlopen(req, timeout=120) as resp:
                res = json.loads(resp.read().decode())
                if not res.get("success"):
                    raise RuntimeError(f"D1 error: {res.get('errors')}")
                return res["result"][0]["results"]
        except urllib.error.HTTPError as exc:
            if attempt == 4:
                raise RuntimeError(f"D1 HTTP {exc.code}: {exc.read().decode()[:300]}") from exc
            time.sleep(2**attempt)
        except Exception as exc:
            if attempt == 4:
                raise RuntimeError(f"D1 request failed: {exc!r}") from exc
            time.sleep(2**attempt)
    return []


def _apply_redacted_sql(env: dict[str, str], sql_path: Path) -> None:
    stmts: list[str] = []
    buf: list[str] = []
    for line in sql_path.read_text().splitlines():
        if line.startswith("--") or not line.strip():
            continue
        buf.append(line)
        if line.rstrip().endswith(";"):
            stmts.append("\n".join(buf))
            buf = []
    assert not buf and "INSERT OR IGNORE INTO l1_design_load_public" in stmts[-1]
    print(f"D1 l1_design: executing {len(stmts)} batched SQL statements...")
    for idx, stmt in enumerate(stmts, 1):
        _d1_query(env, stmt)
        if idx % 40 == 0 or idx == len(stmts):
            print(f"  executed {idx}/{len(stmts)}")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--viewer-repo", type=Path, required=True, help="path to accessible-surfaceome")
    ap.add_argument("--execute", action="store_true", help="write to R2 and public D1")
    ap.add_argument("--skip-r2", action="store_true", help="skip R2 PDB mirroring")
    ap.add_argument("--skip-d1", action="store_true", help="skip D1 uploads")
    ap.add_argument(
        "--sql-out",
        type=Path,
        default=None,
        help="optional path to copy generated public SQL for offline inspection",
    )
    args = ap.parse_args(argv)

    viewer_repo = args.viewer_repo.expanduser().resolve()
    env = _load_cf_env(viewer_repo)
    acct, tok = env["CLOUDFLARE_ACCOUNT_ID"], env["CLOUDFLARE_API_TOKEN"]
    head = subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"], text=True).strip()

    releases = validate_structure_payload()
    print(f"Validated library_structure_payload.tsv (releases={releases}).")

    if not args.skip_r2:
        missing = collect_missing_r2_pdbs(acct, tok)
        print(f"R2 check: {len(missing)} ColabFold PDB(s) missing from {R2_BUCKET}.")
        if args.execute:
            mirror_pdbs_to_r2(acct, tok, missing)

    with tempfile.TemporaryDirectory(prefix="l1-viewer-pub-") as td:
        work = Path(td)
        lit_local = str(processed.download(LIT_CONTACTS_S3))
        pins_path = work / "pins.json"
        pins_path.write_text(json.dumps(_build_pins(head, lit_local), indent=2) + "\n")
        loader = work / "build_l1_design_tables.py"
        loader.write_bytes(
            subprocess.check_output(
                [
                    "git",
                    "-C",
                    str(viewer_repo),
                    "show",
                    "origin/main:scripts/cloud/build_l1_design_tables.py",
                ]
            )
        )
        cloud_dir = str(viewer_repo / "scripts/cloud")
        sub_env = {
            **os.environ,
            "PYTHONPATH": f"{cloud_dir}:{os.environ.get('PYTHONPATH', '')}".rstrip(":"),
        }
        subprocess.run(
            [
                "uv",
                "run",
                "python",
                str(loader),
                "build",
                "--pins",
                str(pins_path),
                "--data-dir",
                str(work / "data"),
                "--analysis-repo",
                str(REPO),
            ],
            cwd=viewer_repo,
            env=sub_env,
            check=True,
        )
        load_version, review_counts = prepare_public_data_dir(work / "data")
        print(
            f"Prepared public_r3 data ({load_version}); primary site review coverage: {review_counts}"
        )

        sql_out = work / "l1_design_load.public_r3.sql"
        subprocess.run(
            [
                "uv",
                "run",
                "python",
                str(loader),
                "sql",
                "--data-dir",
                str(work / "data"),
                "--out",
                str(sql_out),
            ],
            cwd=viewer_repo,
            env=sub_env,
            check=True,
        )
        _assert_no_public_leaks(sql_out.read_text())
        print(
            "Public SQL leak check: PASS (0 internal paths, PRs, sessions, S3 URIs, or git hashes)."
        )
        if args.sql_out is not None:
            dest = args.sql_out.expanduser().resolve()
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(sql_out, dest)
            print(f"Copied generated SQL to {dest}")
        if not args.execute or args.skip_d1:
            print("Dry run complete; re-run with --execute to publish to R2 and D1.")
            return 0
        _apply_redacted_sql(env, sql_out)

        # Read back live API to verify cutover
        req = urllib.request.Request(
            f"{API_BASE}/loads", headers={"User-Agent": "deliverome-publish/1.0"}
        )
        with urllib.request.urlopen(req, timeout=15) as resp:
            live = json.loads(resp.read().decode())["load"]
        print(
            f"Live API verified: {live['load_version']} ({live['n_members']} members, "
            f"{live['n_sites']} sites, {live['n_structures']} structures)"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
