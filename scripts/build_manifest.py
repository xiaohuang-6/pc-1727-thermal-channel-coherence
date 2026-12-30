#!/usr/bin/env python3
"""Build or verify deterministic sorted SHA-256 manifest.json."""

from __future__ import annotations

import hashlib
import json
import pathlib
import sys

if not __debug__:
    print("FATAL: Assertions must be enabled (do not pass -O / PYTHONOPTIMIZE).", file=sys.stderr)
    sys.exit(2)

ROOT = pathlib.Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "manifest.json"
EXCLUDE_NAMES = {"manifest.json", ".DS_Store"}
EXCLUDE_DIRS = {".git", "__pycache__"}


def _sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def compute_entries() -> list[dict[str, object]]:
    entries = []
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        if any(part in EXCLUDE_DIRS for part in p.relative_to(ROOT).parts):
            continue
        if p.name in EXCLUDE_NAMES or p.suffix in {".pyc", ".pyo"}:
            continue
        if p.name == "crosscheck" and p.parent.name == "cpp":
            continue
        rel = p.relative_to(ROOT).as_posix()
        entries.append({"path": rel, "sha256": _sha256(p), "size_bytes": p.stat().st_size})
    entries.sort(key=lambda e: str(e["path"]))
    return entries


def main() -> None:
    mode = sys.argv[1] if len(sys.argv) > 1 else "build"
    actual = compute_entries()
    if mode == "build":
        obj = {"schema": "pc-manifest/1", "file_count": len(actual), "files": actual}
        MANIFEST.write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n")
        print(f"MANIFEST_BUILT files={len(actual)}")
    elif mode == "verify":
        if not MANIFEST.is_file():
            print("MANIFEST_MISSING", file=sys.stderr)
            sys.exit(1)
        expected = json.loads(MANIFEST.read_text())
        exp_files = expected["files"]
        if len(exp_files) != len(actual) or exp_files != actual:
            exp_map = {e["path"]: e["sha256"] for e in exp_files}
            act_map = {e["path"]: e["sha256"] for e in actual}
            for k in sorted(set(exp_map) | set(act_map)):
                if exp_map.get(k) != act_map.get(k):
                    print(f"MANIFEST_MISMATCH: {k} exp={exp_map.get(k)} act={act_map.get(k)}", file=sys.stderr)
            sys.exit(1)
        print(f"MANIFEST_OK files={len(actual)}")
    else:
        raise ValueError(f"Unknown mode: {mode}")


if __name__ == "__main__":
    main()
