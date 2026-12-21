"""Save the five rung builds at every commit an order of record was made from, so no order
depends on a git branch staying alive.

``synthesis_compliance.py`` reads each rung's ``constructs_l1_<rung>.fasta`` / ``.tsv`` with
``git show`` at a pinned commit. The final order's commit is on ``main``, but two earlier
orders and one refold proof were made from the draft integration branch
(``claude/l1-draft-integration-b6c53e``), whose commits are not on ``main``; deleting that
branch would destroy their inputs. This script packs the ten files at each commit into one
tarball per commit under ``BUNDLE_PREFIX`` (new dated keys, never overwritten) and records each
file's SHA-256 in ``rung_builds_saved.json``. ``check`` re-downloads every bundle and compares.

Requested by the coordinator (2026-11-14, independent audit item B1); implemented by the
Claude Code session l1-reviewer-package.

    uv run --locked python save_rung_builds.py save
    uv run --locked python save_rung_builds.py check
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import sys
import tarfile
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
REL = HERE.relative_to(REPO).as_posix()
RECORD = HERE / "rung_builds_saved.json"
BUNDLE_PREFIX = "sprint4/s4e9-orf-design-fg-panel/pinned-inputs/rung-builds/"
RUNGS = ("nterm", "multipass", "type3", "internal", "cterm")
#: commit -> what was made from it
COMMITS = {
    "d5d883e8527eed58eb10c78188ffecc943a32ea6": "order of record 2026-12-20-mouse-chimera-panel (cut in its PR)",
    "baf002f5bc4f651b5829f52fd7b76d3d9784d72a": "order of record 2026-12-15-isoform-cleanup-38 (cut in its PR)",
    "7c65a9857b99bc4b29cf6d529c0a0611d654e6b3": "order of record 2026-12-13-oversized-lyso-tx (cut in its PR)",
    "8479a0bc0cb683ebf551f154f11c61750031b17f": "order of record 2026-12-14-ortholog-refseq-fixes (cut in its PR)",
    "ea713c05b32fe1e28798e137f5fd45b156bcc87b": "order of record 2026-12-15-ortholog-refseq-fixes-r2 (cut in its PR)",
    "2809c26b5b3d5b70a8d0874d1df100e626a4afa0": "order of record 2026-12-13-oversized-26 (cut in its PR)",
    "8c78d6a75c9437f961822b415ef326ac3eea00d4": "order of record 2026-12-13-iso-orth-1loop (cut in its PR)",
    "84b9119c6c3e05500cb9f7b29a4e9ae1e1a0f0b1": "order of record 2026-12-12-s3e8-18 (cut in its PR)",
    "1003e44c364042291258cf96b5041cab63628d5e": "order of record 2026-12-09-pre-freeze-i11c (TMDET & SYGQ-clean geometry & biology cleanup: 3,341 inserts, 0 sequon splits, 0 O|M boundaries, 0 long-loop TM edges, 0 mask m/c/x violations)",
    "942344d212442beaab8fd67d1a19649a2bea9e66": "order of record 2026-12-09-pre-freeze-i11b (TMDET-clean geometry & biology cleanup: 3,341 inserts, 0 sequon splits, 0 O|M boundaries, 0 long-loop TM edges, 0 TMDET m violations)",
    "c329410c295db635375961fdc940ef87b6c5c903": "order of record 2026-12-09-pre-freeze-i11 (objective geometry & biology cleanup: 0 sequon splits, 0 O|M boundaries, 0 long-loop TM edges, 62 loop upgrades + 13 redundant drops)",
    "1b67fb25fea5ae9b51f0d0d3ba80a9c8a177f2bf": "order of record 2026-12-09-pre-freeze-i10 (Bucket 1-3 upgrades: 76 refold-verified improvements, TNFSF13B C-term revert, CD52 mature peptide protection, clean Option 2 reasons)",
    "9b816b39186cb8988a8e6bf3b63b48e313a05e25": "order of record 2026-12-09-pre-freeze-i9b (28 drops, 118 >=25aa-spaced internal replaces, 13 N-term fixes, 1 C-term stalk)",
    "d34ff8ca3b4d3cdf8293643c1a4f650d5402c3f3": "order of record 2026-12-09-pre-freeze-i9 (Option 2 dossier concern triage: 28 drops, 126 internal replaces, 13 N-term fixes, 1 C-term stalk)",
    "90f4466fdfdbfa3ef342f0270068a011dba6120b": "order of record 2026-12-07-pre-freeze-i7 (cut in its PR)",
    "73504a5e12d9a64341a222d60c710a43e4510b64": "order of record 2026-12-07-pre-freeze-i6 (cut in its PR)",
    "821e6be075ce243ee3815d8f92fa0966ea90d056": "order of record 2026-12-06-pre-freeze-i5 (cut in its PR)",
    "303d82d3526f6f316823def3e36390a7a9246a44": "order of record 2026-12-05-pre-freeze-i4 (cut in its PR)",
    "7954d3b73beb753bf48220474a6ca2a45e20b527": (
        "order of record 2026-12-02-pre-freeze-i2 (systemic PDB-primary/Schweke-secondary homomer veto, >=25 aa physical-loop spacing, Clause-3 snorkels, 76 Modal refolds)"
    ),
    "a95d01d072d1f18304597895861e466b9ad7b747": (
        "order of record 2026-12-02-pre-freeze-i (systemic PDB-primary/Schweke-secondary homomer veto, Clause-3 snorkels, 76 Modal refolds)"
    ),
    "6f865f88fd570bfdceb3c6edcc3bfdbc1933bc1e": (
        "order of record 2026-12-02-pre-freeze-h (EF1a p0076 default, 150 isoforms + 200 orthologs, S8E1 union loop/snorkel rules, <=3 arms cap)"
    ),
    "88c509250e90f1faea9f81d2bd7043bcabe0eaa6": (
        "order of record 2026-11-30-pre-freeze-f (7 MHC-I/MR1 alpha3-stalks, PANX1 rescue, 2 clash swaps, SLCO6A1 a2 drop, 4 backup arms, own_ref rescoring)"
    ),
    "3d2819077b40a0dc04d7436fa678b87602c53ac9": (
        "order of record 2026-11-30-pre-freeze-g (31 Type III Igk, 9 short-N-tail multipass Igk, CRHR2 Igk 1-19 swap, L1CAM/SIGLEC16 weak-SP Igk)"
    ),
    "4422a9c4c6e2a5569e8a38a7190ef12046e5ddf2": (
        "order of record 2026-11-25-pre-freeze-e (built from pre-freeze-d rung arms)"
    ),
    "e3336caf6b0e4c084cbfeec9e5d189015794284e": "order of record 2026-11-23-pre-freeze (cut in its PR)",
    "eada671a4ac7067c47990ec35900a69d87fb5255": "order of record 2026-11-23-v8-veto (cut in its PR)",
    "33f248073d4e92562b18e61bfa23d66d9a653dcd": "order of record 2026-11-22-v8 (cut in its PR)",
    "a911286f2823777cf643568a14b330e9f4d0d62a": "order of record 2026-11-22-rebuild (cut in its PR)",
    "8432c0104c8fdaa57e78173d18fc5bb7064d91bd": "order of record 2026-11-21-snorkel-modules (cut in its PR)",
    "cde93c8cc8be6549578ecc1278f3b74b83c6ad5b": "order of record 2026-11-21-arm-linkers (cut in its PR)",
    "541c6c18d50c4da2c77a16122ba63aa22e9abf45": "order of record 2026-11-15-final-e (cut in its PR)",
    "4532a4d6374c1af156fa0ad7e69af208cb48bd7c": "order of record 2026-11-14-final-d (cut in its PR)",
    "903f913595d5ad34d8673dadf5e88d26740d5768": "order of record 2026-11-14-final-c (main)",
    "d6ab509371ddd9b84822afc171fb0cc2640746fe": "order of record 2026-11-14-final-b (main)",
    "cdb780686e700831271d68adbb9a3028788efa3d": "final order of record 2026-11-14-final (main)",
    "496d34825df6362b9abedb9c9a361e588c71e75d": (
        "superseded order 2026-11-13-one-arm-renamed (draft integration branch, not on main)"
    ),
    "5cfd91c02d2d7e889097e55b48d874277ff1306e": (
        "l1-tag-refold's ordered-construct proof, tag_refold/verify_ordered_constructs.py "
        "(draft integration branch, not on main)"
    ),
}


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def files_at(commit: str) -> dict[str, bytes]:
    from deliverome_analysis.core.provenance import read_pinned_bytes

    out = {}
    for rung in RUNGS:
        for ext in ("fasta", "tsv"):
            name = f"constructs_l1_{rung}.{ext}"
            out[name] = read_pinned_bytes(commit, f"{REL}/{name}", repo=REPO)
    return out


def pack(files: dict[str, bytes]) -> bytes:
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w", format=tarfile.PAX_FORMAT) as tar:
        for name in sorted(files):
            info = tarfile.TarInfo(name)
            info.size, info.mtime = len(files[name]), 0
            tar.addfile(info, io.BytesIO(files[name]))
    return buf.getvalue()


def save() -> int:
    from deliverome_analysis.core.s3 import processed

    existing = json.loads(RECORD.read_text()).get("bundles", {}) if RECORD.exists() else {}
    record = {"bundles": {}}
    for commit, what in COMMITS.items():
        key = f"{BUNDLE_PREFIX}{commit[:8]}/rung_builds.tar"
        if commit in existing and processed.exists(key):
            record["bundles"][commit] = existing[commit]
            continue
        files = files_at(commit)
        data = pack(files)
        if not processed.exists(key):
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "rung_builds.tar"
                path.write_bytes(data)
                processed.upload(path, key)
        record["bundles"][commit] = {
            "made": what,
            "key": f"processed://{key}",
            "sha256": sha256(data),
            "files": {n: sha256(b) for n, b in sorted(files.items())},
        }
    record["implemented_by"] = "Claude Code session l1-reviewer-package, 2026-11-14"
    RECORD.write_text(json.dumps(record, indent=2) + "\n")
    print(f"saved {len(COMMITS)} rung-build bundles")
    return 0


def check() -> str:
    from deliverome_analysis.core.s3 import processed

    record = json.loads(RECORD.read_text())["bundles"]
    for rec in record.values():
        data = Path(processed.download(rec["key"].removeprefix("processed://"))).read_bytes()
        if sha256(data) != rec["sha256"]:
            raise SystemExit(f"{rec['key']}: SHA-256 changed")
        with tarfile.open(fileobj=io.BytesIO(data)) as tar:
            got = {m.name: sha256(tar.extractfile(m).read()) for m in tar.getmembers()}
        if got != rec["files"]:
            raise SystemExit(f"{rec['key']}: member files differ from the record")
    # the final order's inputs: the files synthesis_compliance read must be the saved ones
    synth = json.loads((HERE / "synthesis_compliance_summary.json").read_text())
    ref = next(iter(set(synth["input_refs"].values())))
    if record.get(ref, {}).get("files") != synth["input_sha256"]:
        raise SystemExit(f"the order's rung builds at {ref[:8]} are not the saved ones")
    return f"{len(record)} rung-build bundles saved and unchanged; the order's inputs match"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("command", choices=("save", "check"))
    args = ap.parse_args(argv)
    if args.command == "save":
        return save()
    print(check())
    return 0


if __name__ == "__main__":
    sys.exit(main())
