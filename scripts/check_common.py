"""Shared utilities and strict optimization-flag guards for PC-1603 verification."""
from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path
from typing import Any


def enforce_no_optimize() -> None:
    """Refuse Python -O / -OO / PYTHONOPTIMIZE runs with exit code 2."""
    env_opt = os.environ.get("PYTHONOPTIMIZE", "")
    if (not __debug__) or (env_opt != "" and env_opt != "0"):
        sys.stderr.write(
            f"ERROR: Refusing optimized Python execution (__debug__={__debug__}, "
            f"PYTHONOPTIMIZE={env_opt!r}). Run without -O / PYTHONOPTIMIZE.\n"
        )
        sys.exit(2)


ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(path: Path, payload: dict[str, Any]) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    path.write_text(text, encoding="utf-8")
    return sha256_file(path)


def arb_contains_zero(x) -> bool:
    return bool(x.contains(0))


def arb_mid_str(x, digits: int = 24) -> str:
    return x.str(digits, radius=False)
