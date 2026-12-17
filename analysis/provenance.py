#!/usr/bin/env python3
"""Shared provenance helpers for SU(2) gate runners."""

from __future__ import annotations

import hashlib
import subprocess
from pathlib import Path


def git_provenance(root: Path) -> dict[str, object]:
    """Return HEAD commit SHA and whether the working tree has uncommitted changes."""
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
    status = subprocess.check_output(["git", "status", "--porcelain"], cwd=root, text=True).strip()
    return {
        "git_commit": commit,
        "git_dirty": bool(status),
    }


def sha256_file(path: Path) -> str:
    """Return SHA-256 hex digest of a file; raises FileNotFoundError if missing."""
    if not path.exists():
        raise FileNotFoundError(f"Required binary/file for provenance hash not found: {path}")
    return hashlib.sha256(path.read_bytes()).hexdigest()
