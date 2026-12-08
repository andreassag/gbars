#!/usr/bin/env python3
"""Lightweight repository file-hygiene check for pre-commit."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import tomllib

CONFLICT_PREFIXES = (b"<" * 7 + b" ", b">" * 7 + b" ")
CONFLICT_MID = b"=" * 7


def tracked_files() -> list[Path]:
    out = subprocess.check_output(["git", "ls-files", "-z"])
    return [Path(p.decode("utf-8")) for p in out.split(b"\0") if p]


def main() -> int:
    errors: list[str] = []
    for path in tracked_files():
        if not path.is_file():
            continue
        s = path.as_posix()
        if s.startswith("tests/fixtures/") or s.endswith((".gbp", ".gz", ".png", ".whl")):
            continue
        raw = path.read_bytes()
        for line in raw.splitlines():
            if line.startswith(CONFLICT_PREFIXES) or line == CONFLICT_MID:
                errors.append(f"{s}: contains merge conflict marker")
                break
        if s.endswith(".toml"):
            try:
                tomllib.loads(raw.decode("utf-8"))
            except Exception as exc:
                errors.append(f"{s}: invalid TOML: {exc}")
        if raw and not raw.endswith(b"\n") and s != "python/gbars/py.typed":
            errors.append(f"{s}: missing trailing newline")
        if b"\r\n" in raw:
            errors.append(f"{s}: contains CRLF line endings")
    if errors:
        for err in errors:
            print(f"hygiene error: {err}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
