#!/usr/bin/env python3
"""Fail if staged (or, with --all, tracked) files look like person-level or large data.

Checks: forbidden extensions, paths under results/ or data/, files over a size limit, and delimited
tables whose header contains person-identifier columns.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

FORBIDDEN_EXT = {
    ".bam", ".cram", ".bai", ".crai", ".vcf", ".gz", ".bcf", ".parquet", ".pkl", ".h5", ".hdf5",
    ".fastq", ".fq", ".ipynb",
}
FORBIDDEN_DIRS = ("results/", "data/")
ID_COLUMN = re.compile(
    r"^(person_id|research_id|participant_id|sample_id|individual_id|patient_id|mrn|ehr_id)$", re.I
)
MAX_BYTES = 5 * 1024 * 1024
TABLE_EXT = {".tsv", ".csv", ".txt", ".tab"}


def listed_files(all_tracked: bool) -> list[str]:
    cmd = ["git", "ls-files"] if all_tracked else ["git", "diff", "--cached", "--name-only", "--diff-filter=ACM"]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return [line for line in out.splitlines() if line]


def problems_for(path: str) -> list[str]:
    p = Path(path)
    found: list[str] = []
    if p.suffix.lower() in FORBIDDEN_EXT:
        found.append(f"forbidden file type {p.suffix}")
    if path.startswith(FORBIDDEN_DIRS):
        found.append("under results/ or data/")
    if not p.exists():
        return found
    if p.stat().st_size > MAX_BYTES:
        found.append(f"larger than {MAX_BYTES // (1024 * 1024)} MB")
    if p.suffix.lower() in TABLE_EXT:
        with open(p, errors="replace") as fh:
            header = fh.readline().rstrip("\n")
        for col in re.split(r"[\t,]", header):
            if ID_COLUMN.match(col.strip().strip('"')):
                found.append(f"header has person-identifier column {col.strip()!r}")
                break
    return found


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true", help="check all tracked files, not only staged")
    args = ap.parse_args()
    bad = {f: pr for f in listed_files(args.all) if (pr := problems_for(f))}
    if bad:
        print("Blocked: possible person-level or large data in the commit:", file=sys.stderr)
        for f, pr in bad.items():
            print(f"  {f}: {'; '.join(pr)}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
