#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMPDIR_WORK="$(mktemp -d)"
trap 'rm -rf "$TMPDIR_WORK"' EXIT

gzip -d -c "$SCRIPT_DIR/solve_fixed.cpp.gz" > "$TMPDIR_WORK/solve_fixed.cpp"
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror \
    "$TMPDIR_WORK/solve_fixed.cpp" -o "$TMPDIR_WORK/solve_fixed"

python3 -B "$SCRIPT_DIR/scripts/verify_all.py" \
    --repo "$SCRIPT_DIR" \
    --solver "$TMPDIR_WORK/solve_fixed" \
    "$@"
