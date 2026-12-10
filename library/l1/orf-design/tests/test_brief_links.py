"""Offline link-integrity tests for BRIEF.md and its rendered reviewer HTML.

Catches broken internal anchors, unpublished file links, raw internal repo paths
(``analysis/sprint*`` or ``scratch/*``), malformed URLs, invalid viewer IDs, and
auto-linked genes absent from the surfaceome catalog (e.g., intracellular ``KIAA1549``).
"""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
S4E9 = HERE.parent
PKG = S4E9 / "reviewer-package"
BRIEF = PKG / "BRIEF.md"

sys.path.insert(0, str(PKG))
import render_brief  # noqa: E402


def _rendered_hrefs() -> list[str]:
    html = render_brief.body_html(BRIEF, "HEAD", clean_paths=True)
    return re.findall(r'href="([^"]+)"', html)


def test_render_brief_defaults_to_clean_paths():
    """Default render must emit public library/l1/* URLs, never raw analysis/sprint* paths."""
    html = render_brief.body_html(BRIEF, "HEAD")
    hrefs = re.findall(r'href="([^"]+)"', html)
    raw_repo_links = [
        u
        for u in hrefs
        if "github.com/Deliverome-Project/deliverome-surfaceome-library-v1/" in u
        and any(tok in u for tok in ("/analysis/sprint", "/scratch/"))
    ]
    assert not raw_repo_links, (
        f"Rendered brief emitted raw internal repo paths: {raw_repo_links[:5]}"
    )


def test_brief_relative_links_exist_on_disk():
    """Every relative markdown link in BRIEF.md must resolve to a real file or directory."""
    text = BRIEF.read_text()
    missing = []
    for target in re.findall(r"\]\(([^)#\s]+)(?:#[^)\s]*)?\)", text):
        if target.startswith(("http://", "https://", "mailto:")):
            continue
        p = (BRIEF.parent / target).resolve()
        if not p.exists():
            missing.append(target)
    assert not missing, f"BRIEF.md has broken relative links: {missing}"


def test_brief_github_main_links_exist_and_are_clean():
    """Every absolute GitHub blob/tree/main link in BRIEF.md must resolve on disk and avoid sprint/scratch paths."""
    repo_root = HERE.parents[3]
    text = BRIEF.read_text()
    broken = []
    dirty = []
    for url in re.findall(
        r"\]\((https://github\.com/Deliverome-Project/deliverome-surfaceome-library-v1/[^)#\s]+)",
        text,
    ):
        if any(tok in url for tok in ("sprint4", "s4e9", "/scratch/")):
            dirty.append(url)
        m = re.search(r"/deliverome-surfaceome-library-v1/(?:blob|tree)/main/(.+)", url)
        if m:
            rel = m.group(1)
            # In the monorepo, library/l1/... links are rewritten on export; check in exported review repo.
            if (repo_root / "EXPORT_MANIFEST.json").exists() and not (repo_root / rel).exists():
                broken.append(url)
            elif not (repo_root / "EXPORT_MANIFEST.json").exists() and rel.startswith("data/"):
                broken.append(url)
    assert not dirty, f"BRIEF.md has internal sprint/scratch GitHub URLs: {dirty}"
    assert not broken, f"BRIEF.md has broken GitHub main URLs: {broken}"


def test_no_malformed_or_stale_pre_freeze_github_urls():
    """Catch auto-linked bare filenames (http://LICENSING.md) or stale pre-freeze paths."""
    hrefs = _rendered_hrefs()
    bad = [
        u
        for u in hrefs
        if u.startswith("http://LICENSING.md")
        or "2026-11-23-pre-freeze/reference_overrides.tsv" in u
    ]
    assert not bad, f"Malformed or stale URLs in rendered brief: {bad}"


def test_viewer_links_are_valid_active_ids_and_catalog_genes():
    """Every ?m=l1-pXXXX ID must exist in l1_tag_paths.tsv, and every /<GENE>/ page in the catalog."""
    with (S4E9 / "l1_tag_paths.tsv").open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    id_col = next(c for c in rows[0] if "id" in c.lower())
    valid_ids = {r[id_col].strip() for r in rows if r.get(id_col)}

    with (PKG / "gate_lists/01_surface_evidence.tsv").open() as fh:
        catalog_genes = {
            r["gene"].strip() for r in csv.DictReader(fh, delimiter="\t") if r.get("gene")
        }

    hrefs = _rendered_hrefs()
    bad_ids = []
    bad_genes = []
    for u in hrefs:
        if "surfaceome.deliverome.org/v1-review/?m=" in u:
            cid = u.split("?m=")[-1].split("&")[0]
            if cid not in valid_ids:
                bad_ids.append(u)
        elif m := re.match(r"^https://surfaceome\.deliverome\.org/([A-Z0-9-]+)/$", u):
            gene = m.group(1)
            if gene not in catalog_genes:
                bad_genes.append(u)

    assert not bad_ids, f"Invalid viewer member IDs: {bad_ids}"
    assert not bad_genes, f"Gene links absent from surfaceome catalog (would 404): {bad_genes}"
