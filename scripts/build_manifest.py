#!/usr/bin/env python3
"""Build SHA-256 manifest.json for PC-112 repository files."""
from __future__ import annotations

import hashlib
import json
import pathlib
import sys

if sys.flags.optimize != 0:
    print("ERROR: python3 -O / PYTHONOPTIMIZE is refused.", file=sys.stderr)
    sys.exit(2)

ROOT = pathlib.Path(__file__).resolve().parent.parent

EXCLUDE_DIRS = {".git", "__pycache__", "build"}
EXCLUDE_NAMES = {"manifest.json"}


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files() -> list[pathlib.Path]:
    files: list[pathlib.Path] = []
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT)
        if any(part in EXCLUDE_DIRS for part in rel.parts):
            continue
        if rel.name in EXCLUDE_NAMES:
            continue
        if rel.suffix in {".pyc", ".pyo", ".pdf", ".tex"}:
            continue
        if rel.parts[0] == "trace":
            continue
        if rel.name == "crosscheck_bin":
            continue
        files.append(p)
    return sorted(files, key=lambda q: q.relative_to(ROOT).as_posix())


def main() -> None:
    entries = []
    for p in collect_files():
        rel = p.relative_to(ROOT).as_posix()
        entries.append(
            {
                "path": rel,
                "size_bytes": p.stat().st_size,
                "sha256": sha256_file(p),
            }
        )
    manifest = {
        "problem": "PC-112",
        "schema": "pc-manifest/1",
        "hash_algorithm": "sha256",
        "file_count": len(entries),
        "files": entries,
    }
    out = ROOT / "manifest.json"
    out.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {out} ({len(entries)} files).")


if __name__ == "__main__":
    main()
