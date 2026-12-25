#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

echo "==> Running deterministic Python constant & identity verification..."
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 "$ROOT/scripts/verify_constants.py"

if [ ! -f "$ROOT/paper/main.pdf" ]; then
  echo "ERROR: Missing compiled PDF: $ROOT/paper/main.pdf" >&2
  exit 1
fi

echo "ALL CHECKS PASSED."
