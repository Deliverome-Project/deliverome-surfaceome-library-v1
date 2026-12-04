"""Verify that every hyperlink in BRIEF.md or a live Google Doc resolves cleanly.

Usage:
    # Offline + live GitHub/R2/viewer check on BRIEF.md (rendered with clean library/l1/* paths):
    uv run --locked python check_brief_links.py

    # Audit every hyperlink in a live Google Doc (fails on any 404 unless marked with a
    # Google Doc comment containing 'Broken until release' when --allow-release-pending is set):
    AGY_ACCOUNT=becca@deliverome.org uv run --locked python check_brief_links.py \
        --doc-id 1EBT_HYro8ArknWNKFB-NLAvSQMO_XNRoafMRXPeCfgo --allow-release-pending
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import re
import subprocess
import sys
import urllib.error
import urllib.request
from pathlib import Path

HERE = Path(__file__).parent
S4E9 = HERE.parent
REVIEW_REPO = "Deliverome-Project/deliverome-surfaceome-library-v1"
REVIEW_URL_RE = re.compile(
    rf"^https://github\.com/{re.escape(REVIEW_REPO)}/(?:blob|tree)/main/(.+?)(?:#.*)?$"
)
IGNORE_BOT_BLOCK_HOSTS = ("www.linkedin.com", "www.biorxiv.org", "doi.org")


def public_repo_targets(repo: str = REVIEW_REPO) -> set[str]:
    """Return every file path and directory prefix currently live on ``repo`` main."""
    raw = subprocess.check_output(
        ["gh", "api", f"repos/{repo}/git/trees/main?recursive=1"]
    ).decode()
    tree = json.loads(raw)["tree"]
    paths = {item["path"] for item in tree}
    dirs: set[str] = set()
    for p in paths:
        parts = p.split("/")
        for i in range(1, len(parts)):
            dirs.add("/".join(parts[:i]))
    return paths | dirs


def valid_l1_candidate_ids() -> set[str]:
    tp = S4E9 / "l1_tag_paths.tsv"
    with tp.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    id_col = next(c for c in rows[0] if "id" in c.lower())
    return {r[id_col].strip() for r in rows if r.get(id_col)}


def check_http(url: str) -> tuple[str, int, str]:
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7)"},
    )
    try:
        with urllib.request.urlopen(req, timeout=12) as resp:
            return (url, resp.status, "")
    except urllib.error.HTTPError as exc:
        return (url, exc.code, str(exc))
    except Exception as exc:
        return (url, -1, str(exc))


def audit_urls(
    urls: list[str],
    *,
    repo_targets: set[str],
    valid_ids: set[str],
    release_marked_paths: set[str] | None = None,
    check_external: bool = True,
) -> dict[str, list[str]]:
    """Classify every unique URL into broken, release_pending_marked, or ok."""
    release_marked_paths = release_marked_paths or set()
    broken: list[str] = []
    marked_pending: list[str] = []
    external_to_check: list[str] = []

    for u in sorted(set(urls)):
        if u.endswith("/<bucket") or "<bucket>" in u:
            continue
        if not re.match(r"^https?://[^/\s]+\.[^/\s]+", u) or u.startswith("http://LICENSING.md"):
            broken.append(f"[malformed] {u}")
            continue
        m = REVIEW_URL_RE.match(u)
        if m:
            rel = m.group(1).rstrip("/")
            if rel in repo_targets:
                continue
            if rel in release_marked_paths:
                marked_pending.append(f"[waiting-release, commented] {rel}")
            else:
                broken.append(f"[404 on {REVIEW_REPO} main] {u}")
            continue
        if "surfaceome.deliverome.org/v1-review/?m=" in u:
            cid = u.split("?m=")[-1].split("&")[0]
            if cid not in valid_ids:
                broken.append(f"[invalid viewer ID {cid}] {u}")
            continue
        if check_external and "github.com/" + REVIEW_REPO not in u:
            external_to_check.append(u)

    if check_external and external_to_check:
        with concurrent.futures.ThreadPoolExecutor(max_workers=16) as ex:
            for u, code, msg in ex.map(check_http, external_to_check):
                if code in (200, 203, 301, 302):
                    continue
                if any(h in u for h in IGNORE_BOT_BLOCK_HOSTS) and code in (-1, 403, 503, 520, 999):
                    continue
                broken.append(f"[HTTP {code}] {u} ({msg[:80]})")

    return {"broken": sorted(broken), "marked_pending": sorted(marked_pending)}


def doc_release_marked_paths(doc_id: str) -> set[str]:
    """Return every repo-relative path explicitly marked 'Broken until release' in open doc comments."""
    raw = subprocess.check_output(
        ["gdrive", "readonly", "list-comments", doc_id, "--json"]
    ).decode()
    data = json.loads(raw)
    comments = data if isinstance(data, list) else data.get("comments", [])
    marked: set[str] = set()
    for c in comments:
        if c.get("resolved"):
            continue
        txt = c.get("content") or ""
        if "broken until release" not in txt.lower():
            continue
        for hit in re.findall(r"`([^`]+)`", txt):
            marked.add(hit.rstrip("/"))
    return marked


def extract_doc_urls(doc_id: str) -> list[str]:
    raw = subprocess.check_output(["gdocs", "readonly", "extract-links", doc_id, "--json"]).decode()
    items = json.loads(raw)
    return [x["url"] for x in items if x.get("url")]


def extract_brief_urls() -> list[str]:
    sys.path.insert(0, str(HERE))
    import render_brief as rb

    html = rb.body_html(HERE / "BRIEF.md", "HEAD", clean_paths=True)
    return [u for u in re.findall(r'href="([^"]+)"', html) if u.startswith(("http://", "https://"))]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--doc-id", help="Google Doc ID to audit (defaults to rendered BRIEF.md)")
    ap.add_argument(
        "--allow-release-pending",
        action="store_true",
        help="Allow 404s on links explicitly marked with an open 'Broken until release' comment",
    )
    ap.add_argument(
        "--skip-external",
        action="store_true",
        help="Skip live HTTP checks on non-GitHub external URLs",
    )
    args = ap.parse_args(argv)

    repo_targets = public_repo_targets()
    valid_ids = valid_l1_candidate_ids()
    if args.doc_id:
        urls = extract_doc_urls(args.doc_id)
        marked = doc_release_marked_paths(args.doc_id) if args.allow_release_pending else set()
        label = f"Google Doc {args.doc_id}"
    else:
        urls = extract_brief_urls()
        marked = set()
        label = "BRIEF.md (rendered with clean_paths=True)"

    res = audit_urls(
        urls,
        repo_targets=repo_targets,
        valid_ids=valid_ids,
        release_marked_paths=marked,
        check_external=not args.skip_external,
    )
    print(f"Audited {len(set(urls))} unique URLs in {label}:")
    print(f"  Broken (unmarked):          {len(res['broken'])}")
    print(f"  Release-pending (marked):   {len(res['marked_pending'])}")
    for line in res["marked_pending"]:
        print(f"  NOTE:   {line}")
    for line in res["broken"]:
        print(f"  BROKEN: {line}")
    return 1 if res["broken"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
