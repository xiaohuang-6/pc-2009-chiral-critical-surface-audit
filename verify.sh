#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B verify.py
PYC_COUNT="$(find "$SCRIPT_DIR" -name '*.pyc' -o -name '__pycache__' | wc -l)"
if [ "$PYC_COUNT" -ne 0 ]; then
  echo "ERROR: PYC_COUNT=$PYC_COUNT" >&2
  exit 1
fi
echo "PYC_COUNT=0"
