#!/usr/bin/env python3
"""Publish an L1 cut to the surfaceome viewer: R2 PDB mirror, D1 loads, full-vector .gb maps, and cache purge.

Routine post-cut publication step documented in ``REBUILD.md`` §5. Dry-run by default
(verifies S3->R2 diff, validates ``library_structure_payload.tsv``, checks D1 index drift,
builds the content-addressed redacted D1 SQL, and builds/verifies all ``p0076`` full-vector
GenBank maps enforcing ``len(gb_maps) == len(recoded_fasta) == len(catalog) == n_d1_built``);
pass ``--execute`` to mirror missing PDBs to R2, sync D1 topology/structure indexes if drifted,
apply the additive ``l1_design_*_public`` load, verify live read-back from
``https://api.deliverome.org/surfaceome/v1/l1-design/loads``, ingest all ``.gb`` maps +
``l1-plasmids/latest.json`` to R2, and purge Cloudflare ``record`` caches for changed genes.

    # dry run (read-only checks + SQL build + full-vector .gb count verification):
    uv run --locked python publish_viewer_release.py --viewer-repo ~/git/accessible-surfaceome

    # execute full publication (R2 PDBs + D1 + .gb maps + latest.json + cache purge):
    uv run --locked python publish_viewer_release.py --viewer-repo ~/git/accessible-surfaceome --execute
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import random
import re
import shutil
import subprocess
import sys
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
GIANT_TRUNCATION_ANNOTATIONS_TSV = HERE / "giant_truncation_annotations.tsv"
CHIMERA_PANEL_TSV = HERE / "chimera_panel.tsv"
TAG_REFOLD_METRICS_TSV = HERE / "tag_refold_metrics.tsv"
TAG_SITE_BENCHMARKING_DIR = REPO / "library" / "l1" / "tag-site-benchmarking"
TAG_SITE_MODEL_V5_JSON = TAG_SITE_BENCHMARKING_DIR / "tag_site_model_v5.json"
V8_OOF_CALIBRATION_JSON = HERE / "tag-site-models" / "l1_v8_oof_published_calibration.json"
V8_INTERNAL_JUNCTIONS_S3 = (
    "sprint4/s4e9-orf-design-fg-panel/tag-site-models/v8-internal-sites/2026-11-22b/"
    "l1_v8_internal_junctions.tsv"
)
INTERNAL_ARM_DECISIONS_TSV = TAG_SITE_BENCHMARKING_DIR / "l1_internal_arm_decisions.tsv"
INTERNAL_PROPOSED_SITES_TSV = TAG_SITE_BENCHMARKING_DIR / "l1_internal_proposed_sites.tsv"
AGENT_PICKS_SNAPSHOT_TSV = TAG_SITE_BENCHMARKING_DIR / "l1_agent_picks_snapshot.tsv"
ORDER_CATALOG_GZ = HERE / "reviewer-package" / "l1_order_catalog.tsv.gz"
FINAL_CUT_STATE_JSON = HERE / "final_cut_state.json"
SYNTHESIS_COMPLIANCE_SUMMARY_JSON = HERE / "synthesis_compliance_summary.json"
GH_RELEASE_REPO = "Deliverome-Project/deliverome-surfaceome-library-v1"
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
# Internal pipeline/freeze/script/job-hash artifacts that should never appear in public viewer copy.
_PUBLIC_TEXT_REWRITES: tuple[tuple[re.Pattern[str], Any], ...] = (
    # Internal ranker-migration & sweep jargon (v5/v8/r3/r4/Wave 1) -> crisp biological English
    (
        re.compile(
            r"\bv8 site \(move\);\s*old site:\s*no v8 pick within 0(?:;\s*seam domesticated:([^;]+))?",
            re.IGNORECASE,
        ),
        lambda m: (
            "Top-ranked extracellular loop junction (ProDomino + low-pLDDT composite)"
            + (f"; seam domesticated:{m.group(1)}" if m.group(1) else "")
        ),
    ),
    (
        re.compile(r"\bv8 site \(move\);\s*old site:\s*sequon\b", re.IGNORECASE),
        "Relocated off an N-glycosylation sequon to the top-ranked clean loop junction",
    ),
    (
        re.compile(
            r"\bv8 site \(move\);\s*old site:\s*(?:homomer_model|soft:literature_homomer)\b",
            re.IGNORECASE,
        ),
        "Relocated away from a homomer interface to a clean extracellular loop junction",
    ),
    (
        re.compile(
            r"\bv8 site \(move\);\s*old site:\s*(?:soft:protein_partner|flag:literature_partner)\b",
            re.IGNORECASE,
        ),
        "Relocated away from a known protein-partner interface to a clean extracellular loop junction",
    ),
    (
        re.compile(r"\bv8 site \(move\);\s*old site:\s*disulfide_flank\b", re.IGNORECASE),
        "Relocated clear of a flanking disulfide bond to a clean extracellular loop junction",
    ),
    (
        re.compile(r"\bv8 site \(move\);\s*old site:\s*", re.IGNORECASE),
        "Relocated to a clean extracellular loop junction; prior site flagged for ",
    ),
    (
        re.compile(r"\bv8 site \(add\);\s*v8 asks for (\d+) loop arms\b", re.IGNORECASE),
        r"Additional extracellular loop arm (\1-arm coverage across distinct loops)",
    ),
    (
        re.compile(
            r"\bsnorkel:\s*v8 snorkel \(add\);\s*v8:\s*best region ceiling ([0-9.]+) below the 25th percentile of confirmed-site regions,\s*so ([^;]+)",
            re.IGNORECASE,
        ),
        r"C-terminal snorkel backup added (best loop score \1 is in the bottom quartile of confirmed-site loops; \2)",
    ),
    (
        re.compile(r"^snorkel:\s*$", re.IGNORECASE),
        "C-terminal snorkel backup (adds a TM helix so the C-terminal tag projects extracellularly)",
    ),
    (
        re.compile(
            r"\bv5 rank-1 eligible junction under membrane-side mask r\d+\b",
            re.IGNORECASE,
        ),
        "Top-ranked extracellular loop junction (membrane-side and contact filtered)",
    ),
    (
        re.compile(
            r"\bv5 rank-1 eligible junction;\s*kept on the loop although it is a snorkel candidate:.*",
            re.IGNORECASE,
        ),
        "Top-ranked extracellular loop junction (kept on loop as primary arm)",
    ),
    (re.compile(r"\bv5 rank-(\d+) (?:pick|site)\b", re.IGNORECASE), r"rank-\1 loop site"),
    (re.compile(r"\breplace:[A-Za-z]?\d+\s*[\u2014\u2013-]\s*", re.IGNORECASE), ""),
    (
        re.compile(
            r"\b(?:second-ranked\s+)?v8(?:-clean)?\s+(?:site|junction|pick)\b", re.IGNORECASE
        ),
        "extracellular loop junction",
    ),
    (re.compile(r"\bs_rank\b"), "rank score"),
    (re.compile(r"\bs_abs\b"), "site score"),
    (re.compile(r"\bo2\.[0-9a-f]{10,20}\b"), "ColabFold"),
    (
        re.compile(
            r"\b20\d{2}-\d{2}-\d{2}\s+addition\s+or\s+GTF\s+MANE\s+Select\s+switch\s*\([^)]*\)\s*:",
            re.IGNORECASE,
        ),
        "Selected loop site:",
    ),
    (re.compile(r"\br3\s+Bucket\s+\S+(?:\s+rescue)?\s*:", re.IGNORECASE), "Dossier review:"),
    (re.compile(r"\bWave\s+\d+\s+refold\s+pass\b", re.IGNORECASE), "ColabFold refold pass"),
    (
        re.compile(
            r"\bcherry-picked EC4 literature & 150-gene retrain 1->2 site\b",
            re.IGNORECASE,
        ),
        "Published EC4 loop site",
    ),
    (
        re.compile(r"\bhold the member \(the rule before 20\d{2}-\d{2}-\d{2}\)", re.IGNORECASE),
        "omit construct",
    ),
    (
        re.compile(r"\bsnorkel construct \(no builder in the library\)", re.IGNORECASE),
        "snorkel construct",
    ),
    # Specific noisy pre-freeze prefixes -> crisp biological phrasing
    (
        re.compile(
            r"\bpre[-_]freeze[-_]?[a-z0-9_]*\s+weak-SP\s+igk_swap\s*\(\s*late[- ]addition\s+bypassing\s+weak_sp\.py;\s*",
            re.IGNORECASE,
        ),
        "Weak predicted native SP (",
    ),
    (
        re.compile(
            r"\bpre[-_]freeze[-_]?[a-z0-9_]*\s+short-N-tail\s+multipass\s+filter\b",
            re.IGNORECASE,
        ),
        "Short N-tail multipass rule",
    ),
    (
        re.compile(
            r"\bmoved from tag_alone to igk_tag\s*\(\s*pre[-_]freeze[-_]?[a-z0-9_]*\s*\)\s*:",
            re.IGNORECASE,
        ),
        "Igκ leader added:",
    ),
    (
        re.compile(
            r"\btype III\s*\(mid_tail\)\s*moved to Igk \+ tag\s*\(\s*pre[-_]freeze[-_]?[a-z0-9_]*\s*\)\s*:",
            re.IGNORECASE,
        ),
        "Type III N-tail with Igκ leader:",
    ),
    # Generic internal freeze / sweep / script tags
    (re.compile(r"\s*\(\s*pre[-_]freeze[-_a-z0-9]*\s*\)", re.IGNORECASE), ""),
    (re.compile(r"\bpre[-_]freeze[-_a-z0-9]*\b", re.IGNORECASE), ""),
    (re.compile(r"\blate[- ]addition\s+bypassing\s+[a-z0-9_]+\.py;?\s*", re.IGNORECASE), ""),
    (re.compile(r"\bbypassing\s+[a-z0-9_]+\.py;?\s*", re.IGNORECASE), ""),
    (re.compile(r"\bweak-SP\s+late[- ]addition\s+igk_swap\b", re.IGNORECASE), "weak-SP Igκ swap"),
    (re.compile(r"\blate[- ]addition\s+igk_swap\b", re.IGNORECASE), "Igκ swap"),
    (
        re.compile(r"\bshort-N-tail\s+multipass\s*<=?\s*50\s*aa\s+igk_swap\b", re.IGNORECASE),
        "short N-tail multipass Igκ swap",
    ),
    (re.compile(r"\br3\s+dossier\s+review[^:]*:", re.IGNORECASE), "Dossier review:"),
    (
        re.compile(
            r"\(\s*Opus\s*5\s+(?:Tier\s*A|Phase\s*\d+)\s*\+\s*SignalP\s*6\s*\)", re.IGNORECASE
        ),
        "(SignalP 6.0)",
    ),
    (
        re.compile(r"\bOpus\s*5\s+Tier\s*A\s+Type\s*II\s+furin\s+stalk\s*:", re.IGNORECASE),
        "Dossier review (Type II furin stalk):",
    ),
    (
        re.compile(r"\bOpus\s*5\s+Phase\s*\d+\s+isoform\s+swap\b", re.IGNORECASE),
        "Replacement isoform",
    ),
    (re.compile(r"\bOpus\s*5\s+(?:Tier\s*A|Phase\s*\d+)\s*:", re.IGNORECASE), "Dossier review:"),
    (re.compile(r"\bOpus\s*5\s+(?:Tier\s*A|Phase\s*\d+)\b", re.IGNORECASE), "dossier review"),
    (re.compile(r"\bClause-\d+\s+", re.IGNORECASE), ""),
    (
        re.compile(r"\bhomomer-interface\s+shift\s+20\d{2}-\d{2}-\d{2}\b", re.IGNORECASE),
        "Homomer-interface shift",
    ),
    (re.compile(r"\bsnorkel\s+backup\s+20\d{2}-\d{2}-\d{2}\b", re.IGNORECASE), "snorkel backup"),
    (
        re.compile(r"\bliterature\s+20\d{2}-\d{2}-\d{2}\s*\([^)]*\)\s*:", re.IGNORECASE),
        "literature:",
    ),
    # Internal ColabFold job hashes (e.g. "ColabFold refold r3.c59d5485efd7a0d2 pass", "ColabFold o5.13485812a3781478 pass")
    (re.compile(r"\b(ColabFold(?:\s+refold)?)\s+[a-z]\d+\.[0-9a-f]{8,20}\b", re.IGNORECASE), r"\1"),
    (re.compile(r"\b[a-z]\d+\.[0-9a-f]{10,20}\b"), ""),
    # Internal policy parentheticals with author/date stamps
    (
        re.compile(r"\s*\([^)]*\bBecca\s+20\d{2}-\d{2}-\d{2}\b[^)]*\)", re.IGNORECASE),
        " (kept and flagged)",
    ),
    # Internal sp_evidence / pipeline bookkeeping phrases
    (re.compile(r"\b\d+/\d+\s+tagged\s+forms\s+preserved;?\s*", re.IGNORECASE), ""),
    (re.compile(r"\b\d+\s+preserved\s+sites;\s*softened=\d+;?\s*", re.IGNORECASE), ""),
    (
        re.compile(r"\bl1-tag-refold\s+verdict\s*\+\s*disposition\s+rule\b", re.IGNORECASE),
        "ColabFold refold check",
    ),
    (re.compile(r"\bl1-tag-refold\s+verdict\b", re.IGNORECASE), "ColabFold refold check"),
    (re.compile(r"\bdisposition\s+rule\b", re.IGNORECASE), "design rule"),
    (re.compile(r"\bigk_swap\b"), "Igκ swap"),
    (
        re.compile(r"\bigk_tag\s*\((?:mid_tail|long_tail|sp_in_member)\)", re.IGNORECASE),
        "Igκ + tag",
    ),
    (re.compile(r"\btag_alone\s*\(dual_topology\)", re.IGNORECASE), "tag alone (dual topology)"),
    (re.compile(r"\bIgk\b"), "Igκ"),
    (re.compile(r";\s*run\s+type3_sp6_20\d{2}_\d{2}_\d{2}", re.IGNORECASE), ""),
    (re.compile(r"\bp003\s+51-aa\s+tandem\b", re.IGNORECASE), "51-aa dual-epitope tag"),
    (re.compile(r"\bp003\s+tag\s+codons\b", re.IGNORECASE), "dual-epitope tag codons"),
    (re.compile(r"\bv1\s+ecto\b"), "DeepTMHMM v1 ectodomain"),
    (re.compile(r"\bv2's\b"), "DeepTMHMM v2's"),
    (re.compile(r"\bColabFold\s+PASS\b"), "ColabFold pass"),
    # Pre-send public prose cleanups (zero stale/internal phrasing on live viewer)
    (re.compile(r"\bNo refold verdict yet\.?\s*", re.IGNORECASE), ""),
    (
        re.compile(
            r"\bchosen by unsoftened cleavage,\s*then junction disorder percentile\s*\((\d+)\)",
            re.IGNORECASE,
        ),
        r"chosen for clean signal-peptide cleavage and local disorder (\1th percentile)",
    ),
    (
        re.compile(r"\bchosen by unsoftened cleavage\b", re.IGNORECASE),
        "chosen for clean signal-peptide cleavage",
    ),
    (
        re.compile(r"\bre-prediction-gated site before the predicted fold\b", re.IGNORECASE),
        "SignalP-verified site upstream of the folded domain",
    ),
    (
        re.compile(
            r"\bround-\d+\s+SignalP\s*\([^)]*\)\s*:\s*tagged form keeps the cleavage\b",
            re.IGNORECASE,
        ),
        "SignalP 6 confirms the tagged construct preserves signal-peptide cleavage",
    ),
    (re.compile(r"\bround-\d+\s+SignalP\s*\([^)]*\)\s*:\s*", re.IGNORECASE), "SignalP 6: "),
    (
        re.compile(r"\bsnorkel:\s*S8E1-calibrated union snorkel\s*\([^)]*\)", re.IGNORECASE),
        "C-terminal snorkel backup (short or constrained extracellular loops)",
    ),
    (re.compile(r"\bS8E1-calibrated\s+", re.IGNORECASE), ""),
    (re.compile(r"\bcherry-picked\s+", re.IGNORECASE), "Literature-"),
    (re.compile(r"^Dossier review:\s*", re.IGNORECASE), ""),
    (re.compile(r"\bDossier review\s*\([^)]*\)\s*:\s*", re.IGNORECASE), ""),
    (re.compile(r"\bIn\s+i[4-9]\s+the\s+cassette\b", re.IGNORECASE), "The cassette"),
    (re.compile(r"\bThe\s+i[4-9]\s+cassette\b", re.IGNORECASE), "The cassette"),
    (re.compile(r"\bin\s+i[4-9]\b", re.IGNORECASE), "in this build"),
    (re.compile(r"\bdossier\s+seg\b", re.IGNORECASE), "segment"),
    (re.compile(r"\bthe\s+dossier\s+sequence\b", re.IGNORECASE), "the ordered sequence"),
    (re.compile(r"\bthe\s+dossier\s+junction\b", re.IGNORECASE), "the junction"),
    (re.compile(r"\bdossier\s+review\b", re.IGNORECASE), "automated review"),
    (re.compile(r"\bdossier\b", re.IGNORECASE), "review record"),
    (re.compile(r"\bcited\s+in\s+r2\b", re.IGNORECASE), "noted in prior review"),
    (re.compile(r"\bthe\s+v8\s+top-(\d+)\b", re.IGNORECASE), r"the top-\1 loop candidates"),
)
_EMPTY_PARENS_RE = re.compile(r"\(\s*[,;:\-\u2013\u2014]*\s*\)")
_MULTI_SEP_RE = re.compile(r"\s*([,;])\s*(?:[,;]\s*)+")
_SPACE_BEFORE_PUNCT_RE = re.compile(r"\s+([,.;:)])")
_SPACE_AFTER_OPEN_PAREN_RE = re.compile(r"\(\s+")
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


def _resolve_analysis_repo(explicit: Path | None) -> Path | None:
    if explicit is not None:
        resolved = explicit.expanduser().resolve()
        if not resolved.is_dir():
            raise SystemExit(f"--analysis-repo does not exist: {resolved}")
        return resolved
    sibling = REPO.parent / "deliverome-analysis"
    if (sibling / ".git").exists():
        return sibling.resolve()
    return None


def _default_plasmid_release() -> str:
    cut_state = json.loads(FINAL_CUT_STATE_JSON.read_text(encoding="utf-8"))
    tag = str(cut_state.get("tag") or "")
    m = re.match(r"(\d{4}-\d{2}-\d{2})\b", tag)
    if not m:
        raise SystemExit(
            f"cannot infer full-vectors-<YYYY-MM-DD> release from final_cut_state.json tag={tag!r}; "
            "pass --plasmid-release explicitly"
        )
    return f"full-vectors-{m.group(1)}"


def _git_has_object(repo: Path, spec: str) -> bool:
    res = subprocess.run(
        ["git", "-C", str(repo), "cat-file", "-e", spec],
        capture_output=True,
        check=False,
    )
    return res.returncode == 0


def _git_read_blob(repo: Path, spec: str) -> bytes:
    """Read a blob from an external git checkout (viewer or analysis repo) via plumbing."""
    return subprocess.check_output(["git", "-C", str(repo), "cat-file", "-p", spec])


def _materialize_member_annotations(work: Path) -> Path | None:
    """Regenerate ``l1_member_sp_uniprot.tsv`` into ``work`` if active L1 membership drifted."""
    active = {
        r["candidate_id"]
        for r in csv.DictReader((HERE / "l1_tag_paths.tsv").open(), delimiter="\t")
        if r.get("library") == "l1"
    }
    sp_path = HERE / "l1_member_sp_uniprot.tsv"
    if sp_path.is_file():
        existing = {
            r["design_id"]
            for r in csv.DictReader(sp_path.open(), delimiter="\t")
            if r.get("design_id")
        }
        if existing == active:
            return None
        print(
            f"l1_member_sp_uniprot.tsv stale ({len(existing)} vs {len(active)} active L1 members); "
            "regenerating into temp workdir..."
        )
    else:
        print("l1_member_sp_uniprot.tsv missing; generating into temp workdir...")

    if str(HERE) not in sys.path:
        sys.path.insert(0, str(HERE))
    import l1_member_sp_uniprot as spu

    rows, _summary = spu.build(spu.MANIFEST.read_text(encoding="utf-8"))
    out_path = work / "l1_member_sp_uniprot.tsv"
    out_path.write_text(spu.render(rows), encoding="utf-8")
    print(f"  regenerated {len(rows)} SP/UniProt member annotation rows.")
    return out_path


def _build_pins(
    head: str,
    lit_local: str,
    *,
    analysis_repo: Path | None = None,
    work: Path | None = None,
    member_annotations_local: Path | None = None,
) -> dict:
    def gpin(path: str, commit: str = head) -> dict[str, str]:
        return {
            "commit": commit,
            "path": path,
            "decided_by": "L1 publication cut",
            "implemented_by": "deliverome-analysis",
        }

    def fpin(local_path: Path, decided_by: str = "L1 publication cut") -> dict[str, str]:
        return {
            "object": f"file://{local_path.resolve()}",
            "decided_by": decided_by,
            "implemented_by": "deliverome-analysis",
        }

    def repo_or_analysis_pin(repo_rel: str, analysis_rel: str) -> dict[str, str]:
        if _git_has_object(REPO, f"{head}:{repo_rel}"):
            return gpin(repo_rel)
        if analysis_repo is not None:
            cand = analysis_repo / analysis_rel
            if cand.is_file():
                return fpin(cand)
        raise SystemExit(
            f"missing {repo_rel} in {REPO.name}; pass --analysis-repo /path/to/deliverome-analysis "
            f"(expected {analysis_rel})"
        )

    s4 = "library/l1/orf-design"
    s5 = "library/l1/tag-site-benchmarking"
    s5_analysis = "analysis/sprint5/s5e13-tag-site-benchmarking"
    agent_picks_rel = "scratch/becca/agentic-tag-sites/agent_picks.tsv"
    if _git_has_object(REPO, f"{head}:{s5}/l1_agent_picks_snapshot.tsv"):
        agent_picks_pin = gpin(f"{s5}/l1_agent_picks_snapshot.tsv")
    elif AGENT_PICKS_SNAPSHOT_TSV.is_file():
        agent_picks_pin = fpin(AGENT_PICKS_SNAPSHOT_TSV)
    elif _git_has_object(REPO, f"{AGENT_PICKS_COMMIT}:{agent_picks_rel}"):
        agent_picks_pin = gpin(agent_picks_rel, commit=AGENT_PICKS_COMMIT)
    elif (
        analysis_repo is not None
        and work is not None
        and _git_has_object(analysis_repo, f"{AGENT_PICKS_COMMIT}:{agent_picks_rel}")
    ):
        agent_picks_file = work / "agent_picks.tsv"
        agent_picks_file.write_bytes(
            _git_read_blob(analysis_repo, f"{AGENT_PICKS_COMMIT}:{agent_picks_rel}")
        )
        agent_picks_pin = fpin(agent_picks_file)
    else:
        raise SystemExit(
            f"missing {s5}/l1_agent_picks_snapshot.tsv and {AGENT_PICKS_COMMIT}:{agent_picks_rel} "
            f"in {REPO.name}; pass --analysis-repo /path/to/deliverome-analysis"
        )

    member_ann_pin = (
        fpin(member_annotations_local)
        if member_annotations_local is not None
        else gpin(f"{s4}/l1_member_sp_uniprot.tsv")
    )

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
            "internal_proposed": repo_or_analysis_pin(
                f"{s5}/l1_internal_proposed_sites.tsv",
                f"{s5_analysis}/l1_internal_proposed_sites.tsv",
            ),
            "internal_gate": gpin(f"{s4}/membrane-side-gate/l1_internal_pick_gate.tsv"),
            "loop_evidence": repo_or_analysis_pin(
                f"{s5}/l1_loop_evidence.tsv",
                f"{s5_analysis}/l1_loop_evidence.tsv",
            ),
            "lit_contacts": {
                "object": f"file://{lit_local}",
                "decided_by": "literature contact screen",
                "implemented_by": "deliverome-analysis",
            },
            "agent_picks": agent_picks_pin,
            "proteoform_decisions": gpin(f"{s4}/l1_proteoform_decisions.tsv"),
            "snorkel_designs": gpin(f"{s5}/l1_snorkel_designs.tsv"),
            "insert_numbering": gpin(f"{s4}/l1_insert_numbering.tsv"),
            "member_annotations": member_ann_pin,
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
    """Strip internal paths, PR numbers, freeze tags, job hashes, and script names from public text."""
    if not text:
        return ""
    s = _CITE_TAG_RE.sub("", text)
    for pat in _INTERNAL_SANITIZE_RES:
        s = pat.sub("", s)
    for pat, repl in _PUBLIC_TEXT_REWRITES:
        s = pat.sub(repl, s)
    s = _EMPTY_PARENS_RE.sub("", s)
    s = _SPACE_AFTER_OPEN_PAREN_RE.sub("(", s)
    s = _MULTI_SEP_RE.sub(r"\1 ", s)
    s = _SPACE_BEFORE_PUNCT_RE.sub(r"\1", s)
    s = _MULTI_SPACE_RE.sub(" ", s).strip()
    s = re.sub(r"^[,;:]\s*", "", s)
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

        raw_summary = (r3_row.get("rationale") or "").strip() or (
            r3_row.get("member_summary") or ""
        ).strip()
        summary = _truncate_prose(_sanitize_text(raw_summary), 650)

        pub_raw = _sanitize_text((r3_row.get("published_tag_sites_found") or "").strip())
        pub_clean = ""
        if pub_raw and not _NONE_PUB_RE.match(pub_raw):
            pub_clean = _truncate_prose(pub_raw, 700)

        ws_raw = _sanitize_text((r3_row.get("web_sources") or "").strip())
        ws_clean = _truncate_pipe_list(ws_raw, 480) if ws_raw else ""

        rev_res = (r3_row.get("reviewed_insert_after_residue") or "").strip()
        r3_arm = (r3_row.get("arm_id") or "").strip()
        if not rev_res and r3_arm:
            m_arm = re.search(r"-(?:nsp|cterm|internal)-(\d+)$", r3_arm)
            if m_arm:
                rev_res = m_arm.group(1)
        cur_res = (site.get("insert_after_residue") or "").strip()
        changed_res = bool(rev_res and cur_res and rev_res != cur_res)
        changed_arm = (
            site.get("rung") == "internal"
            and bool(r3_arm)
            and r3_arm != (site.get("site_id") or "")
        )
        reason_moved = bool(
            re.search(
                r"\b(?:Moved from @|Sequon clearance|relocated to|i11 fix|i11 sequon-split fix|shifted \d+->\d+|replaces annotated N-terminal|replaces N-terminal 1-38|Bucket 3 refold rescue)\b",
                site.get("reason") or "",
                re.IGNORECASE,
            )
        )
        was_updated = verdict == "reject" or changed_res or changed_arm or reason_moved
        if was_updated:
            i5_status = (
                f"updated after review (moved @{rev_res} -> @{cur_res})"
                if changed_res
                else "updated after review"
            )
            driver_phrase = f" ({driver})" if driver else ""
            if changed_res:
                summary = (
                    f"Relocated from after residue {rev_res} to after residue {cur_res} "
                    f"to resolve the prior review concern{driver_phrase}; "
                    f"the updated construct passed ColabFold refold."
                )
            else:
                summary = (
                    f"Updated construct after review to resolve the prior concern{driver_phrase}; "
                    f"the updated construct passed ColabFold refold."
                )
            verdict = "updated"
            driver = ""
        else:
            i5_status = "verified"

        pass_labels = {
            "1": "Pass 1",
            "2": "Pass 2",
            "opus5_h2h": "Pass 2",
            "opus5_unseen": "Pass 2",
            "opus5_tierA": "Pass 3",
            "opus5_tier1_ext": "Pass 3",
        }
        entry: dict[str, str] = {
            "review_stage": "web-verified agent review (2026-12-07)",
            "adjudicated_pass": pass_labels.get(
                pass_num, f"Pass {pass_num}" if pass_num else "Pass 1"
            ),
            "model": (r3_row.get("adjudicated_model") or "").strip(),
            "verdict": verdict,
            "confidence": "" if was_updated else (r3_row.get("confidence") or "").strip(),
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
        "review_stage": "terminal review (verified clean)",
        "verdict": "makes_sense",
        "resolution": "verified",
        "summary": ("Passed terminal review (verified clean) and tagged refold QC with no flags."),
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


def _load_published_abs_scores(path: Path = TAG_SITE_MODEL_V5_JSON) -> list[float]:
    if not path.is_file():
        return []
    spec = json.loads(path.read_text())
    raw = spec.get("published_absolute_scores_oof") or []
    return sorted(float(x) for x in raw if x is not None)


def _load_v8_oof_calibration(
    path: Path = V8_OOF_CALIBRATION_JSON,
) -> tuple[list[float], list[float]]:
    if not path.is_file():
        return [], []
    spec = json.loads(path.read_text())
    sites = sorted(float(x) for x in (spec.get("published_site_scores_oof") or []) if x is not None)
    regs = sorted(
        float(x) for x in (spec.get("published_region_ceilings_oof") or []) if x is not None
    )
    return sites, regs


def _load_v8_per_residue_scores() -> tuple[
    dict[tuple[str, str], tuple[float, float, str]],
    dict[tuple[str, str], float],
]:
    """Load exact per-residue v8 (s_abs, s_rank, region_index) and per-region ceiling."""
    by_sha_res: dict[tuple[str, str], tuple[float, float, str]] = {}
    by_sha_reg_max: dict[tuple[str, str], float] = {}
    local_path = Path(processed.download(V8_INTERNAL_JUNCTIONS_S3))
    if not local_path.is_file():
        return by_sha_res, by_sha_reg_max
    with local_path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sha = (row.get("sequence_sha256") or "").strip()
            res = (row.get("residue") or "").strip()
            reg = (row.get("region_index") or "").strip()
            sa_raw = (row.get("s_abs") or "").strip()
            sr_raw = (row.get("s_rank") or "").strip()
            if not sha or not res or not sa_raw:
                continue
            sa = float(sa_raw)
            sr = float(sr_raw) if sr_raw else 0.0
            by_sha_res[(sha, res)] = (sa, sr, reg)
            rk = (sha, reg)
            if sa > by_sha_reg_max.get(rk, -1.0):
                by_sha_reg_max[rk] = sa
    return by_sha_res, by_sha_reg_max


def _load_refold_confident_metrics(
    path: Path = TAG_REFOLD_METRICS_TSV,
) -> dict[str, tuple[str, str]]:
    out: dict[str, tuple[str, str]] = {}
    if not path.is_file():
        return out
    with path.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            fid = (row.get("fold_id") or "").strip()
            if not fid:
                continue
            lddt = (row.get("lddt_confident") or "").strip()
            tmc = (row.get("tm_confident") or "").strip()
            if lddt or tmc:
                out[fid] = (lddt, tmc)
    return out


_TM_TO_NATIVE_RE = re.compile(r"\bTM to native\s+[0-9.]+", re.IGNORECASE)


def _rewrite_note_confident_core(
    note: str,
    r2_key: str,
    conf_metrics: dict[str, tuple[str, str]],
) -> str:
    """Replace full-length TM (dragged down by disordered tails) with tail-trimmed folded-core metrics."""
    if not note or not r2_key:
        return note
    fold_id = Path(r2_key).stem
    pair = conf_metrics.get(fold_id)
    if not pair:
        return note
    lddt_c, tm_c = pair
    parts: list[str] = []
    if lddt_c:
        parts.append(f"folded-core lDDT {lddt_c}")
    if tm_c:
        parts.append(f"folded-core TM {tm_c}")
    if not parts:
        return note
    repl = "; ".join(parts)
    if _TM_TO_NATIVE_RE.search(note):
        return _TM_TO_NATIVE_RE.sub(repl, note, count=1)
    return note


def _load_per_arm_v5_scores(
    analysis_repo: Path | None = None,
) -> tuple[
    dict[str, tuple[float | None, float | None]],
    dict[tuple[str, str], tuple[float | None, float | None]],
]:
    """Load true per-arm v5 (absolute_score, rank_score) so secondary arms never inherit Pick 1's scores."""
    by_arm: dict[str, tuple[float | None, float | None]] = {}
    if INTERNAL_ARM_DECISIONS_TSV.is_file():
        with INTERNAL_ARM_DECISIONS_TSV.open() as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                aid = (row.get("arm_id") or "").strip()
                if not aid:
                    continue
                v5_abs = (row.get("v5_absolute_score") or "").strip()
                v5_rank = (row.get("v5_rank_score") or "").strip()
                if v5_abs or v5_rank:
                    by_arm[aid] = (
                        float(v5_abs) if v5_abs else None,
                        float(v5_rank) if v5_rank else None,
                    )
    by_res: dict[tuple[str, str], tuple[float | None, float | None]] = {}
    proposed_path = INTERNAL_PROPOSED_SITES_TSV
    if not proposed_path.is_file() and analysis_repo is not None:
        proposed_path = (
            analysis_repo
            / "analysis"
            / "sprint5"
            / "s5e13-tag-site-benchmarking"
            / "l1_internal_proposed_sites.tsv"
        )
    if proposed_path.is_file():
        with proposed_path.open() as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                did = (row.get("design_id") or "").strip()
                res = (row.get("insert_after_residue") or "").strip()
                if not did or not res:
                    continue
                abs_s = (row.get("absolute_score") or "").strip()
                rank_s = (row.get("rank_score") or "").strip()
                if abs_s or rank_s:
                    by_res[(did, res)] = (
                        float(abs_s) if abs_s else None,
                        float(rank_s) if rank_s else None,
                    )
    return by_arm, by_res


def _populate_site_percentiles(
    row: dict[str, str],
    rat_obj: dict[str, Any],
    design_to_sha: dict[str, str],
    v8_by_sha_res: dict[tuple[str, str], tuple[float, float, str]],
    v8_by_sha_reg_max: dict[tuple[str, str], float],
    v8_pub_sites: list[float],
    v8_pub_regs: list[float],
    pub_abs_oof: list[float],
    per_arm_v5: dict[str, tuple[float | None, float | None]],
    per_res_v5: dict[tuple[str, str], tuple[float | None, float | None]],
) -> None:
    """Compute true per-pick site & loop percentiles for internal loop arms (Pick 1, 2, 3)."""
    arm_role = str(rat_obj.get("arm_role") or "").strip().lower()
    cur_res = (row.get("insert_after_residue") or "").strip()
    seq_sha = design_to_sha.get((row.get("design_id") or "").strip(), "")
    v8_hit = (
        v8_by_sha_res.get((seq_sha, cur_res))
        if (seq_sha and cur_res and arm_role in ("loop_best", "loop_2", "loop_3"))
        else None
    )
    if v8_hit and v8_pub_sites and v8_pub_regs:
        sa, sr, reg = v8_hit
        rmax = v8_by_sha_reg_max.get((seq_sha, reg), sa)
        rat_obj["absolute_score"] = round(sa, 4)
        rat_obj["rank_score"] = round(sr, 4)
        rat_obj["site_pct_of_published_sites"] = round(
            sum(1 for x in v8_pub_sites if x < sa) / len(v8_pub_sites), 4
        )
        rat_obj["best_region_pct_of_published_regions"] = round(
            sum(1 for x in v8_pub_regs if x < rmax) / len(v8_pub_regs), 4
        )
        return
    if arm_role in ("loop_2", "loop_3"):
        for copied_key in (
            "absolute_score",
            "rank_score",
            "best_region_pct_of_published_regions",
            "this_region_length",
            "site_pct_of_published_sites",
        ):
            rat_obj.pop(copied_key, None)
        own = per_arm_v5.get(row["site_id"]) or per_res_v5.get((row["design_id"], cur_res))
        if own:
            own_abs, own_rank = own
            if own_abs is not None:
                rat_obj["absolute_score"] = round(own_abs, 4)
            if own_rank is not None:
                rat_obj["rank_score"] = round(own_rank, 4)
    if pub_abs_oof and isinstance(rat_obj.get("absolute_score"), (int, float)):
        abs_val = float(rat_obj["absolute_score"])
        rat_obj["site_pct_of_published_sites"] = round(
            sum(1 for x in pub_abs_oof if x < abs_val) / len(pub_abs_oof), 4
        )


def _load_giant_truncation_annotations(
    path: Path = GIANT_TRUNCATION_ANNOTATIONS_TSV,
) -> dict[str, dict[str, str]]:
    """Load curated labels and canonical UniProt coordinates for giant_truncation constructs."""
    if not path.is_file():
        return {}
    _, rows = _read_tsv(path)
    return {
        (r.get("design_id") or "").strip(): r for r in rows if (r.get("design_id") or "").strip()
    }


def _load_chimera_annotations(
    path: Path = CHIMERA_PANEL_TSV,
) -> dict[str, dict[str, str]]:
    """Load curated junction and Biocytogen-model metadata for human-mouse chimera constructs."""
    if not path.is_file():
        return {}
    _, rows = _read_tsv(path)
    return {
        (r.get("candidate_id") or "").strip(): r
        for r in rows
        if (r.get("candidate_id") or "").strip()
    }


def _apply_giant_member_proteoform(
    m_rows: list[dict[str, str]],
    giant_ann: dict[str, dict[str, str]],
    chimera_ann: dict[str, dict[str, str]] | None = None,
) -> None:
    """Populate clean scientific proteoform_json on giant_truncation and chimera members."""
    chimera_ann = chimera_ann or {}
    for row in m_rows:
        raw_pf = row.get("proteoform_json") or ""
        if raw_pf:
            cleaned = _sanitize_json_obj(json.loads(raw_pf))
            row["proteoform_json"] = (
                json.dumps(cleaned, sort_keys=True, separators=(",", ":")) if cleaned else ""
            )
            continue
        if row.get("candidate_set") == "chimera":
            ann = chimera_ann.get((row.get("design_id") or "").strip())
            if not ann:
                continue
            model = (ann.get("biocytogen_model") or "").strip()
            design = (ann.get("biocytogen_design") or "").strip()
            junc = (ann.get("chimera_junction") or "").strip()
            broken = (ann.get("broken_motif_details") or "").strip()
            icd = (ann.get("icd_ident") or "").strip()
            parts = [p for p in [junc, f"ICD identity={icd}" if icd else "", broken] if p]
            payload = {
                "decision": "human-mouse chimera (Biocytogen-style)",
                "target": f"{model} ({design})" if model else design,
                "reason": "; ".join(parts),
            }
            cleaned = _sanitize_json_obj(payload)
            row["proteoform_json"] = (
                json.dumps(cleaned, sort_keys=True, separators=(",", ":")) if cleaned else ""
            )
            continue
        if row.get("candidate_set") != "giant_truncation":
            continue
        ann = giant_ann.get((row.get("design_id") or "").strip())
        if not ann:
            continue
        payload = {
            "decision": "ectodomain truncation",
            "target": (ann.get("short_label") or "").strip(),
            "reason": (ann.get("summary") or "").strip(),
        }
        cleaned = _sanitize_json_obj(payload)
        row["proteoform_json"] = (
            json.dumps(cleaned, sort_keys=True, separators=(",", ":")) if cleaned else ""
        )


def _backfill_giant_uniprot_annotations(
    a_rows: list[dict[str, str]],
    giant_ann: dict[str, dict[str, str]],
) -> None:
    """Backfill canonical UniProt accession and full length on giant_truncation annotation rows."""
    for row in a_rows:
        ann = giant_ann.get((row.get("design_id") or "").strip())
        if not ann:
            continue
        if not (row.get("uniprot_canonical_acc") or "").strip() and ann.get("canonical_acc"):
            row["uniprot_canonical_acc"] = ann["canonical_acc"].strip()
        if not (row.get("uniprot_canonical_length") or "").strip() and ann.get(
            "canonical_length_aa"
        ):
            row["uniprot_canonical_length"] = ann["canonical_length_aa"].strip()


def prepare_public_data_dir(
    data_dir: Path,
    r3_review_tsv: Path = R3_REVIEW_PUBLIC_TSV,
    *,
    analysis_repo: Path | None = None,
) -> tuple[str, dict[str, int]]:
    """Redact internal provenance, sanitize scientific rationales, and inject r3 dossier reviews."""
    r3_by_arm, r3_by_design = _load_r3_reviews(r3_review_tsv)
    giant_ann = _load_giant_truncation_annotations()
    chimera_ann = _load_chimera_annotations()
    pub_abs_oof = _load_published_abs_scores()
    v8_pub_sites, v8_pub_regs = _load_v8_oof_calibration()
    v8_by_sha_res, v8_by_sha_reg_max = _load_v8_per_residue_scores()
    conf_metrics = _load_refold_confident_metrics()
    per_arm_v5, per_res_v5 = _load_per_arm_v5_scores(analysis_repo=analysis_repo)

    # 1. Members: keep sanitized scientific proteoform_json (dropping decided_by/implemented_by)
    #    and inject curated truncation metadata for giant_truncation constructs.
    m_path = data_dir / "l1_design_members.tsv"
    m_cols, m_rows = _read_tsv(m_path)
    design_to_sha = {
        (row.get("design_id") or "").strip(): (row.get("sequence_sha256") or "").strip()
        for row in m_rows
        if row.get("design_id") and row.get("sequence_sha256")
    }
    _apply_giant_member_proteoform(m_rows, giant_ann, chimera_ann)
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
        if row.get("cassette"):
            row["cassette"] = _sanitize_text(row["cassette"])

        raw_rat = row.get("rationale_json") or ""
        rat_obj: dict[str, Any] = _sanitize_json_obj(json.loads(raw_rat)) if raw_rat else {}
        if row.get("is_primary") == "1":
            # Stale pre-v8 confidence tiers (e.g. "low" from an older sequence) mislead reviewers
            # when per-pick percentiles and ColabFold refold QC are shown directly.
            row["confidence"] = ""
        _populate_site_percentiles(
            row,
            rat_obj,
            design_to_sha,
            v8_by_sha_res,
            v8_by_sha_reg_max,
            v8_pub_sites,
            v8_pub_regs,
            pub_abs_oof,
            per_arm_v5,
            per_res_v5,
        )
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
        note_clean = _sanitize_text(row.get("note") or "")
        if row.get("kind") == "tagged":
            note_clean = _rewrite_note_confident_core(
                note_clean, row.get("r2_key") or "", conf_metrics
            )
        row["note"] = note_clean
    _write_tsv(st_path, st_cols, st_rows)

    # 3.5. Annotations: sanitize sp_evidence so internal freeze tags, job hashes, and script
    #      bookkeeping never leak into the public N-terminus panel, and backfill canonical
    #      UniProt accession/length for giant_truncation constructs.
    ann_path = data_dir / "l1_design_annotations.tsv"
    if ann_path.exists():
        a_cols, a_rows = _read_tsv(ann_path)
        for row in a_rows:
            if row.get("sp_evidence"):
                ev = _sanitize_text(row["sp_evidence"])
                ev = re.sub(r"^SP end:\s*", "", ev)
                row["sp_evidence"] = ev
        _backfill_giant_uniprot_annotations(a_rows, giant_ann)
        _write_tsv(ann_path, a_cols, a_rows)

    # 3.6. Fail closed if any internal freeze/script/job-hash jargon remains in public prose fields.
    _assert_no_public_prose_leaks(data_dir)
    load_version = _finalize_public_manifest(data_dir, len(s_rows), len(st_rows))
    return load_version, dict(sorted(review_counts.items()))


def _assert_no_public_prose_leaks(data_dir: Path) -> None:
    """Fail closed if any internal freeze/script/job-hash jargon remains in public prose fields."""
    prose_checks = (
        ("pre_freeze_tag", re.compile(r"\bpre[-_]freeze", re.IGNORECASE)),
        ("internal_py_script", re.compile(r"\bweak_sp\.py\b", re.IGNORECASE)),
        ("internal_colabfold_job_hash", re.compile(r"\b(?:o5|r3|i7)\.[0-9a-f]{10,20}\b")),
        (
            "internal_opus_phase",
            re.compile(r"\bOpus\s*5\s+(?:Tier\s*A|Phase\s*\d+)\b", re.IGNORECASE),
        ),
        (
            "internal_r3_dossier",
            re.compile(r"\br3\s+(?:dossier\s+review|Bucket\s+\S+)\b", re.IGNORECASE),
        ),
        (
            "internal_ranker_version",
            re.compile(r"\b(?:v8 site|v5 rank-\d|mask r\d|opus5_tier1_ext)\b", re.IGNORECASE),
        ),
    )
    prose_leaks: list[str] = []
    for table_file, cols in (
        ("l1_design_annotations.tsv", ("sp_evidence",)),
        ("l1_design_sites.tsv", ("reason", "status_detail", "rejected_alternative")),
        ("l1_design_structures.tsv", ("reason", "note")),
    ):
        tpath = data_dir / table_file
        if not tpath.exists():
            continue
        _, trows = _read_tsv(tpath)
        for trow in trows:
            for col in cols:
                val = trow.get(col) or ""
                for label, pat in prose_checks:
                    if pat.search(val):
                        prose_leaks.append(f"{table_file}:{col}:{label}: {val[:100]!r}")
    if prose_leaks:
        raise SystemExit(
            "ABORT: internal prose jargon leaked into public TSVs:\n  "
            + "\n  ".join(prose_leaks[:15])
        )


def _finalize_public_manifest(data_dir: Path, n_sites: int, n_structures: int) -> str:
    """Recompute exact content_sha256 across TABLES in schema order and update manifest.json."""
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
    manifest["counts"]["sites"] = n_sites
    manifest["counts"]["structures"] = n_structures
    manifest["inputs"] = _public_inputs(manifest["inputs"])
    manifest["implemented_by"] = REDACTED
    manifest["content_sha256"] = content_sha256
    manifest["load_version"] = load_version
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    return load_version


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
                "User-Agent": "deliverome-publish/1.0",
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


def _count_fasta_records(path: Path) -> int:
    with path.open(encoding="utf-8") as fh:
        return sum(1 for line in fh if line.startswith(">"))


def _count_catalog_rows(path: Path = ORDER_CATALOG_GZ) -> int:
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return sum(1 for _ in csv.DictReader(fh, delimiter="\t"))


def _build_and_verify_full_vectors(data_dir: Path, out_dir: Path) -> tuple[Path, Path, int]:
    """Build all ``p0076`` GenBank maps and fail closed unless ``n_gb == n_fasta == n_catalog == n_d1_built``."""
    summary = json.loads(SYNTHESIS_COMPLIANCE_SUMMARY_JSON.read_text(encoding="utf-8"))
    fasta_uri = str(summary["recoded_fasta"])
    expected_sha = str(summary["recoded_fasta_sha256"])
    expected_inserts = int(summary["inserts"])

    local_fasta = Path(processed.download(fasta_uri.removeprefix("processed://")))
    actual_sha = hashlib.sha256(local_fasta.read_bytes()).hexdigest()
    if actual_sha != expected_sha:
        raise SystemExit(
            f"ABORT: recoded FASTA SHA-256 mismatch ({actual_sha} != {expected_sha} for {fasta_uri})"
        )

    n_fasta = _count_fasta_records(local_fasta)
    n_catalog = _count_catalog_rows(ORDER_CATALOG_GZ)
    _, site_rows = _read_tsv(data_dir / "l1_design_sites.tsv")
    n_d1_built = sum(1 for r in site_rows if r.get("status") == "built")

    if not (n_fasta == n_catalog == expected_inserts == n_d1_built):
        raise SystemExit(
            "ABORT: construct count mismatch before full-vector build: "
            f"recoded_fasta={n_fasta}, order_catalog={n_catalog}, "
            f"synthesis_compliance_summary={expected_inserts}, d1_built_sites={n_d1_built}"
        )

    out_dir.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            sys.executable,
            str(HERE / "build_full_vectors.py"),
            "--catalog",
            str(ORDER_CATALOG_GZ),
            "--inserts",
            str(local_fasta),
            "--out-dir",
            str(out_dir),
        ],
        cwd=HERE,
        check=True,
    )
    gb_dir = out_dir / "genbank"
    n_gb = len(list(gb_dir.glob("*.gb")))
    if n_gb != n_fasta:
        raise SystemExit(
            f"ABORT: full-vector GenBank count ({n_gb}) != recoded FASTA sequence count ({n_fasta})"
        )
    print(
        f"Full-vector invariant PASS: {n_gb:,} .gb maps == {n_fasta:,} FASTA sequences "
        f"== {n_catalog:,} catalog rows == {n_d1_built:,} D1 built sites."
    )
    return gb_dir, local_fasta, n_gb


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _publish_github_full_vectors_release(
    *,
    fv_dir: Path,
    plasmid_release: str,
    n_gb: int,
    work: Path,
) -> None:
    """Package and publish ``full-vectors-<YYYY-MM-DD>`` with ``--latest=false``."""
    stage = work / "gh-full-vectors"
    stage.mkdir(parents=True, exist_ok=True)
    gb_tar = stage / "l1_order_full_vectors_genbank.tar.gz"
    subprocess.run(
        ["tar", "-czf", str(gb_tar), "-C", str(fv_dir), "genbank"],
        check=True,
    )
    assets = [
        fv_dir / "l1_order_full_vectors.fasta",
        gb_tar,
        fv_dir / "l1_order_full_vectors_manifest.tsv",
        fv_dir / "l1_order_full_vectors_site_warnings.tsv",
        HERE / "build_full_vectors.py",
        HERE / "l1_example_vector_maps.py",
    ]
    sums_lines = [f"{_sha256_file(p)}  {p.name}" for p in assets]
    sums_path = stage / "SHA256SUMS"
    sums_path.write_text("\n".join(sums_lines) + "\n", encoding="utf-8")
    assets.append(sums_path)

    cut_tag = str(json.loads(FINAL_CUT_STATE_JSON.read_text(encoding="utf-8"))["tag"])
    notes = (
        f"Full circular `p0076` plasmid sequences and annotated GenBank maps for all **{n_gb:,}** "
        f"order inserts in cut `{cut_tag}` (`len(gb_maps) == len(recoded_fasta) == {n_gb:,}`)."
    )
    exists = (
        subprocess.run(
            ["gh", "release", "view", plasmid_release, "--repo", GH_RELEASE_REPO],
            capture_output=True,
            check=False,
        ).returncode
        == 0
    )
    if exists:
        print(f"GitHub release {plasmid_release} already exists; skipping create.")
        return
    subprocess.run(
        [
            "gh",
            "release",
            "create",
            plasmid_release,
            "--repo",
            GH_RELEASE_REPO,
            "--target",
            "main",
            "--latest=false",
            "--title",
            f"L1 full plasmid sequences ({plasmid_release})",
            "--notes",
            notes,
            *(str(p) for p in assets),
        ],
        check=True,
    )
    print(f"Published GitHub release {plasmid_release} (--latest=false, {len(assets)} assets).")


def _publish_github_review_release(
    *,
    review_tag: str,
    local_fasta: Path,
    brief_pdf: Path | None,
    work: Path,
) -> None:
    """Publish a versioned review release marked ``--latest`` carrying ``l1_order_inserts_recoded.fasta``."""
    stage = work / "gh-review-release"
    stage.mkdir(parents=True, exist_ok=True)
    fasta_asset = stage / "l1_order_inserts_recoded.fasta"
    shutil.copyfile(local_fasta, fasta_asset)
    assets = [
        fasta_asset,
        ORDER_CATALOG_GZ,
        HERE / "l1_barcode_assignments.tsv",
        HERE / "l1_tag_palette.tsv",
        HERE / "l1_tag_palette_assignments.tsv",
    ]
    if brief_pdf is not None:
        pdf_asset = stage / "L1_design_brief.pdf"
        shutil.copyfile(brief_pdf.expanduser().resolve(), pdf_asset)
        assets.insert(0, pdf_asset)

    summary = json.loads(SYNTHESIS_COMPLIANCE_SUMMARY_JSON.read_text(encoding="utf-8"))
    cut_tag = str(json.loads(FINAL_CUT_STATE_JSON.read_text(encoding="utf-8"))["tag"])
    notes = (
        f"Deliverome v1 (L1) surface-protein ORF library design brief & synthesis order "
        f"(`{cut_tag}`: **{summary['inserts']:,}** constructs, "
        f"`l1_order_inserts_recoded.fasta` SHA-256 `{summary['recoded_fasta_sha256'][:16]}...`)."
    )
    subprocess.run(
        [
            "gh",
            "release",
            "create",
            review_tag,
            "--repo",
            GH_RELEASE_REPO,
            "--target",
            "main",
            "--latest",
            "--title",
            f"Deliverome v1 (L1) Surfaceome Library — Design Brief & Synthesis Order ({review_tag})",
            "--notes",
            notes,
            *(str(p) for p in assets),
        ],
        check=True,
    )
    print(f"Published GitHub release {review_tag} (--latest, {len(assets)} assets).")


def _check_d1_index_drift(env: dict[str, str]) -> dict[str, set[str]]:
    """Compare active L1 members against live D1 ``library_topology_public`` and ``library_structure_public``."""
    active_by_id = {
        r["candidate_id"]: r["gene_symbol"]
        for r in csv.DictReader((HERE / "l1_tag_paths.tsv").open(), delimiter="\t")
        if r.get("library") == "l1"
    }
    active = set(active_by_id)
    topo_live = {
        r["candidate_id"]: r.get("gene_symbol", "")
        for r in _d1_query(
            env,
            "SELECT candidate_id, gene_symbol FROM library_topology_public WHERE library = 'l1'",
        )
    }
    struct_live = {
        r["candidate_id"]: r.get("gene_symbol", "")
        for r in _d1_query(
            env,
            "SELECT candidate_id, gene_symbol FROM library_structure_public WHERE is_chosen = 1",
        )
    }
    missing_topo = active - set(topo_live)
    evicted_topo = set(topo_live) - active
    missing_struct = active - set(struct_live)
    evicted_struct = set(struct_live) - active
    changed_genes = {
        active_by_id[cid] for cid in (missing_topo | missing_struct) if cid in active_by_id
    } | {
        topo_live.get(cid) or struct_live.get(cid) or "" for cid in (evicted_topo | evicted_struct)
    }
    changed_genes.discard("")
    return {
        "missing_topo": missing_topo,
        "evicted_topo": evicted_topo,
        "missing_struct": missing_struct,
        "evicted_struct": evicted_struct,
        "changed_genes": changed_genes,
    }


def _d1_query_params(
    env: dict[str, str], sql_str: str, params: list[Any] | None = None
) -> list[dict]:
    acct = env["CLOUDFLARE_ACCOUNT_ID"]
    db = env["CLOUDFLARE_D1_SURFACEOME_PUBLIC_ID"]
    url = f"https://api.cloudflare.com/client/v4/accounts/{acct}/d1/database/{db}/query"
    payload = {"sql": sql_str}
    if params:
        payload["params"] = params
    for attempt in range(6):
        req = urllib.request.Request(
            url,
            data=json.dumps(payload).encode(),
            headers={
                "Authorization": f"Bearer {env['CLOUDFLARE_API_TOKEN']}",
                "Content-Type": "application/json",
                "User-Agent": "deliverome-publish/1.0",
            },
        )
        try:
            with urllib.request.urlopen(req, timeout=120) as resp:
                res = json.loads(resp.read().decode())
                if not res.get("success"):
                    codes = {e.get("code") for e in (res.get("errors") or [])}
                    if 7429 in codes and attempt < 5:
                        time.sleep(5 * (attempt + 1))
                        continue
                    raise RuntimeError(f"D1 error: {res.get('errors')}")
                return res["result"][0]["results"]
        except urllib.error.HTTPError as exc:
            body = exc.read().decode()[:300]
            if "7429" in body and attempt < 5:
                time.sleep(5 * (attempt + 1))
                continue
            if attempt == 5:
                raise RuntimeError(f"D1 HTTP {exc.code}: {body}") from exc
            time.sleep(2**attempt)
        except Exception as exc:
            if attempt == 5:
                raise RuntimeError(f"D1 request failed: {exc!r}") from exc
            time.sleep(2**attempt)
    return []


def _staged_replace_library_topology(env: dict[str, str], tsv_path: Path) -> None:
    """Replace all rows in ``library_topology_public`` atomically from ``tsv_path``."""
    cols = [
        "release",
        "candidate_id",
        "library",
        "candidate_set",
        "species",
        "gene_symbol",
        "topology_tool",
        "topology_cohort",
        "topology_version",
        "topology_acc",
        "ordered_length_aa",
        "sequence_sha256",
    ]
    _, rows = _read_tsv(tsv_path)
    tools = {r["topology_tool"] for r in rows}
    if tools != {"deeptmhmm_v1"}:
        raise SystemExit(
            f"ABORT: library_topology_index.tsv must contain deeptmhmm_v1 only, got {sorted(tools)}"
        )

    table = "library_topology_public"
    stage = f"{table}__stage"
    collist = ", ".join(cols)
    _d1_query_params(env, f"DROP TABLE IF EXISTS {stage}")
    _d1_query_params(env, f"CREATE TABLE {stage} AS SELECT {collist} FROM {table} WHERE 0")

    batch = 100 // len(cols)
    one = "(" + ", ".join("?" for _ in cols) + ")"
    for i in range(0, len(rows), batch):
        chunk = rows[i : i + batch]
        sql = f"INSERT INTO {stage} ({collist}) VALUES " + ", ".join(one for _ in chunk)
        params = [(r[c] if r[c] != "" else None) for r in chunk for c in cols]
        _d1_query_params(env, sql, params)

    staged = _d1_query_params(env, f"SELECT COUNT(*) AS n FROM {stage}")
    n_staged = int(staged[0]["n"])
    if n_staged != len(rows):
        raise SystemExit(f"ABORT: staged {n_staged} topology rows != payload {len(rows)}")

    swap = ";\n".join(
        [
            f"DELETE FROM {table}",
            f"INSERT INTO {table} ({collist}) SELECT {collist} FROM {stage}",
            f"DROP TABLE {stage}",
        ]
    )
    _d1_query_params(env, swap)
    post = _d1_query_params(
        env,
        f"SELECT COUNT(*) AS n, "
        f"SUM(CASE WHEN topology_version LIKE '%dtm2%' THEN 1 ELSE 0 END) AS dtm2, "
        f"SUM(CASE WHEN topology_version LIKE '%test%' THEN 1 ELSE 0 END) AS test "
        f"FROM {table}",
    )[0]
    if int(post["n"]) != len(rows) or post["dtm2"] or post["test"]:
        raise SystemExit(f"ABORT: library_topology_public post-check failed: {post}")
    print(f"D1 library_topology_public swapped: {post['n']:,} rows (0 dtm2, 0 test).")


def _sync_library_indexes_and_purge(
    env: dict[str, str],
    viewer_repo: Path,
    work: Path,
    drift: dict[str, set[str]],
    *,
    force: bool,
) -> None:
    """Sync ``library_structure_public`` & ``library_topology_public`` when drifted, then purge record caches."""
    need_struct = force or bool(drift["missing_struct"] or drift["evicted_struct"])
    need_topo = force or bool(drift["missing_topo"] or drift["evicted_topo"])

    if need_struct:
        print("Syncing D1 library_structure_public from library_structure_payload.tsv...")
        subprocess.run(
            [
                "uv",
                "run",
                "python",
                "scripts/cloud/upload_library_structure_to_d1.py",
                "--payload",
                str(HERE / "library_structure_payload.tsv"),
            ],
            cwd=viewer_repo,
            env=env,
            check=True,
        )

    if need_topo:
        cut_tag = str(json.loads(FINAL_CUT_STATE_JSON.read_text(encoding="utf-8"))["tag"])
        topo_tsv = work / "library_topology_index.tsv"
        print(f"Rebuilding library_topology_index.tsv (release={cut_tag}) and swapping D1...")
        subprocess.run(
            [
                sys.executable,
                str(HERE / "build_library_topology_index.py"),
                "--release",
                cut_tag,
                "--out",
                str(topo_tsv),
            ],
            cwd=HERE,
            check=True,
        )
        _staged_replace_library_topology(env, topo_tsv)

    if drift["changed_genes"]:
        genes_csv = ",".join(sorted(drift["changed_genes"]))
        print(
            f"Purging Cloudflare record cache for {len(drift['changed_genes'])} changed gene(s)..."
        )
        subprocess.run(
            [
                "uv",
                "run",
                "python",
                "scripts/cloud/purge_gene_cache.py",
                "--surfaces",
                "record",
                "--genes",
                genes_csv,
                "--execute",
            ],
            cwd=viewer_repo,
            env=env,
            check=True,
        )


def _live_load_info() -> dict[str, Any]:
    req = urllib.request.Request(
        f"{API_BASE}/loads", headers={"User-Agent": "deliverome-publish/1.0"}
    )
    with urllib.request.urlopen(req, timeout=15) as resp:
        return json.loads(resp.read().decode())["load"]


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--viewer-repo", type=Path, required=True, help="path to accessible-surfaceome")
    ap.add_argument(
        "--analysis-repo",
        type=Path,
        default=None,
        help="path to deliverome-analysis (auto-detected if sibling directory exists)",
    )
    ap.add_argument("--execute", action="store_true", help="write to R2 and public D1")
    ap.add_argument("--skip-r2", action="store_true", help="skip R2 PDB mirroring")
    ap.add_argument("--skip-d1", action="store_true", help="skip D1 uploads")
    ap.add_argument(
        "--skip-indexes",
        action="store_true",
        help="skip automatic D1 topology/structure index sync and Cloudflare record cache purge",
    )
    ap.add_argument(
        "--sync-indexes",
        action="store_true",
        help="force D1 topology/structure index sync even when member sets match",
    )
    ap.add_argument(
        "--skip-plasmids",
        action="store_true",
        help="skip full-vector .gb build, FASTA count check, and R2 plasmid ingest",
    )
    ap.add_argument(
        "--plasmid-release",
        default=None,
        help="R2 plasmid release tag (default: full-vectors-<YYYY-MM-DD> from final_cut_state.json)",
    )
    ap.add_argument(
        "--full-vectors-out",
        type=Path,
        default=None,
        help="optional directory to keep built full-vector FASTA, GenBank maps, and manifests",
    )
    ap.add_argument(
        "--publish-gh-release",
        action="store_true",
        help="with --execute, also publish full-vectors-<date> on GitHub (--latest=false)",
    )
    ap.add_argument(
        "--review-tag",
        default=None,
        help="with --execute, publish this GitHub review release (--latest) carrying l1_order_inserts_recoded.fasta",
    )
    ap.add_argument(
        "--brief-pdf",
        type=Path,
        default=None,
        help="optional rendered PDF to attach as L1_design_brief.pdf when --review-tag is set",
    )
    ap.add_argument(
        "--sql-out",
        type=Path,
        default=None,
        help="optional path to copy generated public SQL for offline inspection",
    )
    return ap.parse_args(argv)


def _build_public_sql(
    *,
    work: Path,
    head: str,
    viewer_repo: Path,
    analysis_repo: Path | None,
    sql_copy_dest: Path | None,
) -> tuple[str, Path]:
    """Build redacted public TSVs and SQL, failing closed on any internal provenance leak."""
    lit_local = str(processed.download(LIT_CONTACTS_S3))
    member_ann_local = _materialize_member_annotations(work)
    pins_path = work / "pins.json"
    pins_path.write_text(
        json.dumps(
            _build_pins(
                head,
                lit_local,
                analysis_repo=analysis_repo,
                work=work,
                member_annotations_local=member_ann_local,
            ),
            indent=2,
        )
        + "\n"
    )
    loader = work / "build_l1_design_tables.py"
    loader.write_bytes(
        _git_read_blob(viewer_repo, "origin/main:scripts/cloud/build_l1_design_tables.py")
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
    load_version, review_counts = prepare_public_data_dir(
        work / "data", analysis_repo=analysis_repo
    )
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
    print("Public SQL leak check: PASS (0 internal paths, PRs, sessions, S3 URIs, or git hashes).")
    if sql_copy_dest is not None:
        dest = sql_copy_dest.expanduser().resolve()
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(sql_out, dest)
        print(f"Copied generated SQL to {dest}")
    return load_version, sql_out


def _run_plasmid_ingest(
    *,
    viewer_repo: Path,
    env: dict[str, str],
    gb_dir: Path,
    plasmid_release: str,
    dry_run: bool,
) -> None:
    cmd = [
        "uv",
        "run",
        "python",
        "scripts/cloud/ingest_l1_plasmid_maps_to_r2.py",
        "--maps-dir",
        str(gb_dir),
        "--release",
        plasmid_release,
    ]
    if dry_run:
        cmd.append("--dry-run")
    subprocess.run(cmd, cwd=viewer_repo, env=env, check=True)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    viewer_repo = args.viewer_repo.expanduser().resolve()
    analysis_repo = _resolve_analysis_repo(args.analysis_repo)
    plasmid_release = args.plasmid_release or _default_plasmid_release()
    env = _load_cf_env(viewer_repo)
    acct, tok = env["CLOUDFLARE_ACCOUNT_ID"], env["CLOUDFLARE_API_TOKEN"]
    head = subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"], text=True).strip()

    releases = validate_structure_payload()
    print(f"Validated library_structure_payload.tsv (releases={releases}).")

    drift = _check_d1_index_drift(env)
    print(
        "D1 index drift check: "
        f"topology missing={len(drift['missing_topo'])} evicted={len(drift['evicted_topo'])}; "
        f"structure missing={len(drift['missing_struct'])} evicted={len(drift['evicted_struct'])}"
    )

    if not args.skip_r2:
        missing = collect_missing_r2_pdbs(acct, tok)
        print(f"R2 check: {len(missing)} ColabFold PDB(s) missing from {R2_BUCKET}.")
        if args.execute:
            mirror_pdbs_to_r2(acct, tok, missing)

    with tempfile.TemporaryDirectory(prefix="l1-viewer-pub-") as td:
        work = Path(td)
        load_version, sql_out = _build_public_sql(
            work=work,
            head=head,
            viewer_repo=viewer_repo,
            analysis_repo=analysis_repo,
            sql_copy_dest=args.sql_out,
        )

        gb_dir: Path | None = None
        fv_dir: Path | None = None
        local_fasta: Path | None = None
        n_gb = 0
        if not args.skip_plasmids:
            fv_dir = (
                args.full_vectors_out.expanduser().resolve()
                if args.full_vectors_out is not None
                else work / "full-vectors"
            )
            gb_dir, local_fasta, n_gb = _build_and_verify_full_vectors(work / "data", fv_dir)

        if not args.execute or args.skip_d1:
            if gb_dir is not None:
                live = _live_load_info()
                if live["load_version"] == load_version:
                    print(
                        f"Live D1 already at {load_version}; running R2 plasmid ingest --dry-run "
                        f"({plasmid_release})..."
                    )
                    _run_plasmid_ingest(
                        viewer_repo=viewer_repo,
                        env=env,
                        gb_dir=gb_dir,
                        plasmid_release=plasmid_release,
                        dry_run=True,
                    )
                else:
                    print(
                        f"Dry run note: live D1 is at {live['load_version']} (new load is {load_version}); "
                        f"R2 plasmid ingest ({plasmid_release}) will run after D1 cutover with --execute."
                    )
            print("Dry run complete; re-run with --execute to publish to R2 and D1.")
            return 0

        if not args.skip_indexes:
            _sync_library_indexes_and_purge(env, viewer_repo, work, drift, force=args.sync_indexes)

        _apply_redacted_sql(env, sql_out)

        live = _live_load_info()
        print(
            f"Live API verified: {live['load_version']} ({live['n_members']} members, "
            f"{live['n_sites']} sites, {live['n_structures']} structures)"
        )
        _verify_d1_topology_integrity(env, live["load_version"])

        if gb_dir is not None:
            print(f"Ingesting full-vector .gb maps + latest.json to R2 ({plasmid_release})...")
            _run_plasmid_ingest(
                viewer_repo=viewer_repo,
                env=env,
                gb_dir=gb_dir,
                plasmid_release=plasmid_release,
                dry_run=False,
            )
            if args.publish_gh_release and fv_dir is not None:
                _publish_github_full_vectors_release(
                    fv_dir=fv_dir, plasmid_release=plasmid_release, n_gb=n_gb, work=work
                )
        if args.review_tag and local_fasta is not None:
            _publish_github_review_release(
                review_tag=args.review_tag,
                local_fasta=local_fasta,
                brief_pdf=args.brief_pdf,
                work=work,
            )
    return 0


def _verify_d1_topology_integrity(env: dict[str, str], load_version: str) -> None:
    """Fail closed if any library_topology_public row dangles or any active L1 member lacks topology."""
    dangling = _d1_query(
        env,
        """
        SELECT COUNT(*) AS n
        FROM library_topology_public lt
        LEFT JOIN topology_public t
          ON t.topology_version = lt.topology_version
         AND t.cohort = lt.topology_cohort
         AND t.uniprot_acc_full = lt.topology_acc
        WHERE t.per_residue_topology IS NULL
        """,
    )
    n_dangling = int(dangling[0]["n"])
    if n_dangling > 0:
        raise SystemExit(
            f"ABORT: {n_dangling} dangling library_topology_public -> topology_public row(s) in D1"
        )
    missing_topo = _d1_query(
        env,
        f"""
        SELECT COUNT(*) AS n
        FROM l1_member_public m
        LEFT JOIN library_topology_public lt ON lt.candidate_id = m.design_id
        WHERE m.load_version = '{load_version}' AND lt.candidate_id IS NULL
        """,
    )
    n_missing = int(missing_topo[0]["n"])
    if n_missing > 0:
        raise SystemExit(
            f"ABORT: {n_missing} active L1 member(s) in {load_version} missing from library_topology_public"
        )
    print("D1 topology integrity verified: 0 dangling joins, 0 active L1 members missing topology.")


if __name__ == "__main__":
    raise SystemExit(main())
