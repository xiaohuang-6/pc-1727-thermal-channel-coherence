#!/usr/bin/env python3
"""Hygiene & math-delimiter validator for PC-1727 repository."""

from __future__ import annotations

import json
import pathlib
import re
import sys

if not __debug__:
    print("FATAL: Assertions must be enabled (do not pass -O / PYTHONOPTIMIZE).", file=sys.stderr)
    sys.exit(2)

ROOT = pathlib.Path(__file__).resolve().parent.parent

FORBIDDEN_EXTS = {".pdf", ".tex", ".bib", ".aux", ".log", ".out"}
# Wait: allow log.md (it ends in .md, not .log)!
LEAK_PATTERNS = [
    r"/global/homes/",
    r"/pscratch/sd/",
    r"OPENPHYSICS-BENCH CANARY",
    r"answer_keys/",
    r"ghp_[A-Za-z0-9]{20,}",
    r"github_pat_[A-Za-z0-9_]{20,}",
    r"xhuang6@lbl\.gov",
    r"xhuang6@nersc",
    r"sk-[A-Za-z0-9]{20,}",
]


def _check_balanced_math(text: str, label: str) -> None:
    # Strip fenced code blocks and inline code spans before counting $ / $$
    stripped = re.sub(r"```.*?```", "", text, flags=re.S)
    stripped = re.sub(r"`[^`\n]*`", "", stripped)
    # Remove escaped literal dollars
    stripped = stripped.replace(r"\$", "")
    dd = stripped.count("$$")
    assert dd % 2 == 0, f"{label}: unbalanced $$ count ({dd})"
    rem = stripped.replace("$$", "")
    sd = rem.count("$")
    assert sd % 2 == 0, f"{label}: unbalanced $ count ({sd})"
    assert "> ```math" not in text, f"{label}: forbidden blockquote math fence"


def main() -> None:
    pyc_count = 0
    leak_hits = 0
    forbidden_files = []
    for p in ROOT.rglob("*"):
        if ".git" in p.parts:
            continue
        if p.name == "__pycache__" or p.suffix in {".pyc", ".pyo"}:
            pyc_count += 1
        if p.is_file():
            if p.suffix.lower() in FORBIDDEN_EXTS:
                forbidden_files.append(str(p.relative_to(ROOT)))
            if p.suffix.lower() in {".md", ".py", ".cpp", ".sh", ".json", ".jsonl", ".txt", ""}:
                if p.name == "check_hygiene.py":
                    continue
                txt = p.read_text(encoding="utf-8", errors="replace")
                for pat in LEAK_PATTERNS:
                    if re.search(pat, txt):
                        print(f"LEAK HIT [{pat}] in {p.relative_to(ROOT)}", file=sys.stderr)
                        leak_hits += 1
            if p.suffix.lower() == ".md":
                txt = p.read_text(encoding="utf-8")
                _check_balanced_math(txt, str(p.relative_to(ROOT)))
            if p.suffix.lower() == ".json":
                json.loads(p.read_text(encoding="utf-8"))

    # Check audit_report.json has zero hardcoded 'verified': true style booleans
    ar_path = ROOT / "data" / "audit_report.json"
    if ar_path.is_file():
        ar = json.loads(ar_path.read_text(encoding="utf-8"))
        for entry in ar["checked_by_calculation"]:
            assert set(["computed_value", "reference_value", "rel_diff", "rel_tol", "flagged"]).issubset(entry.keys())
            assert "verified" not in entry and "confirmed" not in entry

    print(f"PYC_COUNT={pyc_count}")
    print(f"LEAK_HITS={leak_hits}")
    print(f"FORBIDDEN_FILES={len(forbidden_files)}")
    assert pyc_count == 0, f"Found {pyc_count} pyc/pycache entries"
    assert leak_hits == 0, f"Found {leak_hits} leak hits"
    assert not forbidden_files, f"Found forbidden files: {forbidden_files}"
    print("HYGIENE_OK")


if __name__ == "__main__":
    main()
