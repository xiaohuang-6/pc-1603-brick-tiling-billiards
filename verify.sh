#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE || true
python3 -B scripts/verify_all.py full
python3 -B scripts/tamper_tests.py
PYC_COUNT=$(find . -name '*.pyc' -o -name '__pycache__' | wc -l)
test "$PYC_COUNT" -eq 0
echo "verify.sh PASS (PYC_COUNT=$PYC_COUNT)"
