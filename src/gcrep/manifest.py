"""Run manifests: record what produced an output (commit, parameters, input checksums)."""

from __future__ import annotations

import hashlib
import json
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path


def sha256_file(path: str | Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while block := fh.read(chunk):
            h.update(block)
    return h.hexdigest()


def git_state(repo: str | Path = ".") -> dict:
    """Commit hash and dirty flag, or None values when not in a git repo."""

    def run(*args: str) -> str | None:
        try:
            out = subprocess.run(
                ["git", "-C", str(repo), *args], capture_output=True, text=True, check=True
            )
            return out.stdout.strip()
        except (subprocess.CalledProcessError, FileNotFoundError):
            return None

    commit = run("rev-parse", "HEAD")
    status = run("status", "--porcelain")
    return {"commit": commit, "dirty": None if status is None else bool(status)}


def build_manifest(stage: str, params: dict, inputs: list[str | Path], repo: str | Path = ".") -> dict:
    return {
        "stage": stage,
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "git": git_state(repo),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "params": params,
        "inputs": {str(p): sha256_file(p) for p in inputs},
    }


def write_manifest(path: str | Path, stage: str, params: dict, inputs: list[str | Path], repo: str | Path = ".") -> dict:
    manifest = build_manifest(stage, params, inputs, repo)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        json.dump(manifest, fh, indent=2, sort_keys=True)
        fh.write("\n")
    return manifest
