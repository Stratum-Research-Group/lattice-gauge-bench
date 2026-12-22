#!/usr/bin/env python3
"""Shared provenance and run-manifest helpers for SU(2) gate runners and analysis scripts."""

from __future__ import annotations

import hashlib
import json
import os
import secrets
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

_CROCKFORD = "0123456789ABCDEFGHJKMNPQRSTVWXYZ"


def generate_ulid() -> str:
    """Generate a 26-character Crockford Base32 ULID."""
    ts_ms = int(time.time() * 1000) & ((1 << 48) - 1)
    rand_80 = int.from_bytes(secrets.token_bytes(10), "big")
    val = (ts_ms << 80) | rand_80
    chars = []
    for _ in range(26):
        chars.append(_CROCKFORD[val & 0x1F])
        val >>= 5
    return "".join(reversed(chars))


def iso_now() -> str:
    """Return current local time in ISO 8601 format with UTC offset."""
    return datetime.now().astimezone().isoformat(timespec="seconds")


def git_provenance(root: Path) -> dict[str, object]:
    """Return HEAD commit SHA, dirty flag, and list of dirty paths."""
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
    status = subprocess.check_output(["git", "status", "--porcelain"], cwd=root, text=True).rstrip("\n")
    dirty_paths = [line[3:].strip() for line in status.splitlines() if line.strip()]
    return {
        "git_commit": commit,
        "git_dirty": bool(dirty_paths),
        "git_dirty_paths": dirty_paths,
    }


def sha256_file(path: Path) -> str:
    """Return SHA-256 hex digest of a file; raises FileNotFoundError if missing."""
    if not path.exists():
        raise FileNotFoundError(f"Required binary/file for provenance hash not found: {path}")
    return hashlib.sha256(path.read_bytes()).hexdigest()


def file_record(path: Path) -> dict[str, object]:
    """Return {path, sha256, bytes} for an existing file."""
    return {
        "path": str(path),
        "sha256": sha256_file(path),
        "bytes": path.stat().st_size,
    }


def write_manifest(
    manifest_path: Path,
    *,
    run_id: str,
    started_at: str,
    finished_at: str | None,
    kind: str,
    name: str,
    binary_path: Path,
    inputs: list[Path],
    outputs: list[Path],
    numbers: dict[str, object],
    status: str = "ok",
    error: str | None = None,
    config_chain: dict[str, object] | None = None,
    root: Path | None = None,
) -> Path:
    """Write a run manifest JSON file and return its path."""
    repo_root = root or Path(__file__).resolve().parent.parent
    prov = git_provenance(repo_root)
    env_record = {"OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS", "")}
    manifest: dict[str, object] = {
        "run_id": run_id,
        "started_at": started_at,
        "finished_at": finished_at,
        "kind": kind,
        "name": name,
        "argv": sys.argv,
        "cwd": os.getcwd(),
        "env": env_record,
        **prov,
        "binary_path": str(binary_path),
        "binary_sha256": sha256_file(binary_path),
        "inputs": [file_record(p) for p in inputs],
        "outputs": [file_record(p) for p in outputs],
        "numbers": numbers,
        "status": status if error is None else f"{status}: {error}",
    }
    if config_chain is not None:
        manifest["config_chain"] = config_chain
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest_path
