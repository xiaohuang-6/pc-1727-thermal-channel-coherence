#!/usr/bin/env bash
set -euo pipefail

# Refuse Python optimization flags (literal exit 2)
if [[ "${PYTHONOPTIMIZE:-}" != "" && "${PYTHONOPTIMIZE:-0}" != "0" ]]; then
  echo "FATAL: PYTHONOPTIMIZE=${PYTHONOPTIMIZE} is forbidden (assertions must be enabled)." >&2
  exit 2
fi

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export FLINT_NUM_THREADS=1
export PYTHONHASHSEED=0

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

# Clean any stale bytecode or binary
rm -rf cpp/crosscheck
rm -rf scripts/__pycache__ tests/__pycache__

echo "=== [1/7] Run theorem & audit scripts ==="
python3 scripts/prove_theorem_1.py
python3 scripts/prove_theorem_2.py
python3 scripts/prove_theorem_3.py
python3 scripts/prove_theorem_4.py
python3 scripts/prove_theorem_5.py
python3 scripts/audit_literature.py

echo "=== [2/7] Generate deterministic figures ==="
python3 scripts/make_figures.py

echo "=== [3/7] Compile & run independent ISO C++17 cross-check ==="
g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o cpp/crosscheck -lm
./cpp/crosscheck | python3 scripts/compare_cpp.py
rm -f cpp/crosscheck

echo "=== [4/7] Hygiene & math delimiter audit ==="
python3 scripts/check_hygiene.py

echo "=== [5/7] Verify SHA-256 manifest ==="
python3 scripts/build_manifest.py verify

echo "=== [6/7] Run 36 adversarial tamper tests ==="
python3 tests/tamper_test.py

echo "=== [7/7] Final hygiene & zero-bytecode double-check ==="
python3 scripts/check_hygiene.py
echo "VERIFY_SH=PASS"
