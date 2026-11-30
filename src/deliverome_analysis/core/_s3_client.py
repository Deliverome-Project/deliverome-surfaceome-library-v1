"""Account-level S3 plumbing: key patterns, offline mirror config, credentials, and client."""

from __future__ import annotations

import os
import re
from functools import lru_cache
from pathlib import Path
from typing import Any

from deliverome_analysis.core.env import load_env

# A key under processed must live inside an experiment folder:
#   sprint{N}/s{N}e{M}-{slug}/<anything>
# Mirrors the analysis/ on-disk layout, the raw/ layout, and the experiment
# naming convention enforced by .github/workflows/enforce-experiment-naming.yml.
_PROCESSED_KEY_PATTERN = re.compile(r"^sprint\d+/s\d+e\d+-[a-z0-9]+(-[a-z0-9]+)*/.+$")

# Allowlisted prefixes that bypass the experiment-folder pattern check:
#   _ci_smoke/   — transient probe objects written by CI smoke tests
#   scratch/     — a throwaway area with per-user subfolders (e.g. scratch/becca/)
#                  for onboarding + quick exploration, not tied to an experiment ID
#   constructs/  — the machine-readable mirror of the plasmid registry. These are
#                  inputs shared across experiments, not the output of any one, so
#                  the experiment-folder shape does not fit. Benchling stays the
#                  canonical source of truth; this is the copy analyses (and
#                  agents) read without anything living on a laptop. It is in the
#                  processed bucket on purpose: processed allows overwrite, so a
#                  re-export can correct a map, whereas external is append-only
#                  and a mis-named key there is permanent. Layout is by status,
#                  read from the Plasmid inventory: constructs/ordered/p003.gb,
#                  constructs/designed/p0076.gb, and third-party maps under
#                  constructs/reference/{source}/, e.g. reference/addgene/52961.gbk.
# Anything matched here is still confined to the processed bucket — the
# exemption is only about the in-bucket key shape, not access scope.
# db/: the rebuilt SQLite indexes (deliverome_analysis.qcdb). Only the build writes there, and
# every row in them is derived from files inside experiment folders.
_PROCESSED_KEY_EXEMPT_PREFIXES: tuple[str, ...] = ("_ci_smoke/", "scratch/", "constructs/", "db/")

# A key under external must be source- and version-scoped:
#   {source}/{version}/<anything>          e.g. uniprot/2026_03/human.tsv
# The version segment is what makes external append-only in practice: a new
# snapshot goes to a NEW version prefix rather than overwriting the old one.
# Scientists have no delete on this bucket (explicit IAM Deny), so writing to
# an existing key would only pile up object versions nobody can clean —
# publish under a fresh {version} instead.
_EXTERNAL_KEY_PATTERN = re.compile(r"^[a-z0-9][a-z0-9._-]*/[a-z0-9][a-z0-9._-]*/.+$")

# Offline mirror: a local folder laid out as ``<mirror>/<raw|processed|external>/<key>``.
# With DELIVEROME_S3_MIRROR set, reads come from the folder and never reach S3, so a
# frozen input bundle can be replayed without credentials (the s4e9 reviewer package).
# DELIVEROME_S3_MIRROR_MODE=record instead reads from S3 as usual and copies each object
# it reads into the folder, which is how such a bundle is collected. Writes always go to
# S3 and are refused in read mode, so a replay cannot publish anything.
_MIRROR_ENV = "DELIVEROME_S3_MIRROR"
_MIRROR_MODE_ENV = "DELIVEROME_S3_MIRROR_MODE"


def _mirror() -> tuple[Path, str] | None:
    """(mirror folder, "read" | "record") when an offline mirror is configured."""
    root = os.environ.get("DELIVEROME_S3_MIRROR")
    if not root:
        return None
    mode = os.environ.get("DELIVEROME_S3_MIRROR_MODE") or "read"
    if mode not in ("read", "record"):
        raise ValueError(f"{_MIRROR_MODE_ENV} must be 'read' or 'record', not {mode!r}")
    return Path(root), mode


def _region() -> str:
    """AWS region. Default us-east-1; override with S3_REGION."""
    load_env()
    return os.environ.get("S3_REGION") or os.environ.get("AWS_REGION") or "us-east-1"


def _endpoint_url() -> str | None:
    """Optional endpoint override for S3-compatible providers.

    Returns None for plain AWS S3 (boto3 builds the endpoint from the
    region). Returns the override for R2 / Spaces / MinIO / etc.
    """
    load_env()
    return os.environ.get("S3_ENDPOINT_URL") or None


def _build_client(access_key: str | None = None, secret_key: str | None = None) -> Any:
    """Build an S3 client.

    With explicit keys, use them. Without, omit the credential kwargs entirely so
    boto3 falls back to its default chain -- which is what lets CI authenticate by
    assuming a role via GitHub OIDC instead of holding a long-lived key.
    """
    import boto3
    from botocore.config import Config

    kwargs: dict[str, Any] = {
        "service_name": "s3",
        "region_name": _region(),
        "config": Config(
            signature_version="s3v4",
            retries={"max_attempts": 5, "mode": "standard"},
            s3={"addressing_style": "virtual"},
        ),
    }
    if access_key and secret_key:
        kwargs["aws_access_key_id"] = access_key
        kwargs["aws_secret_access_key"] = secret_key

    endpoint = _endpoint_url()
    if endpoint:
        kwargs["endpoint_url"] = endpoint

    return boto3.client(**kwargs)


def credentials_available() -> bool:
    """True if boto3 can resolve credentials by any means.

    Covers the explicit ``S3_ACCESS_KEY_ID`` pair, standard ``AWS_*`` variables, an
    instance profile, and an assumed web-identity role. Tests gate on this rather than
    on the presence of two specific variables, so migrating CI to OIDC cannot silently
    turn the live suite into a no-op.
    """
    import boto3

    load_env()
    if os.environ.get("S3_ACCESS_KEY_ID") and os.environ.get("S3_SECRET_ACCESS_KEY"):
        return True
    try:
        return boto3.Session().get_credentials() is not None
    except Exception:
        # Unresolvable credentials are the answer to this question, not an error.
        return False


@lru_cache(maxsize=1)
def client() -> Any:
    """Boto3 S3 client, preferring ``S3_ACCESS_KEY_ID`` / ``S3_SECRET_ACCESS_KEY``.

    One credential per scientist, least-privilege per bucket: read-only on ``raw``,
    read+write-never-delete on ``external``, read+write on ``processed``. So ``raw``
    and ``external`` stay immutable server-side even though a single key backs all
    three accessors.

    When those variables are absent, fall back to boto3's default credential chain.
    That is how CI authenticates -- it assumes a role via GitHub OIDC and holds no
    long-lived key. Scientists are unaffected: an explicit pair always wins.
    """
    load_env()
    access_key = os.environ.get("S3_ACCESS_KEY_ID")
    secret_key = os.environ.get("S3_SECRET_ACCESS_KEY")
    if access_key and secret_key:
        return _build_client(access_key, secret_key)

    if not credentials_available():
        raise RuntimeError(
            "No AWS credentials found. Set S3_ACCESS_KEY_ID and S3_SECRET_ACCESS_KEY "
            "in .env (see .env.example), or provide credentials another way boto3 "
            "understands -- an assumed role, an instance profile, or AWS_* variables."
        )
    return _build_client()


def _refuse_write_in_mirror(key: str) -> None:
    m = _mirror()
    if m is not None and m[1] == "read":
        raise RuntimeError(
            f"refusing to upload {key!r}: {_MIRROR_ENV} is set, so this is an offline replay"
        )


def _provenance_metadata(key: str) -> dict[str, str]:
    """S3 user metadata: the commit, dirty flag, script and lock hashes that made the file."""
    from deliverome_analysis.core.provenance import provenance, warn_if_dirty

    stamp = provenance()
    warn_if_dirty(stamp, key)
    return stamp
