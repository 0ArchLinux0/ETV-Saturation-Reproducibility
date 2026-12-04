#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p code/build results
LOG=results/reproduction-public.log
: > "$LOG"
exec > >(tee -a "$LOG") 2>&1

echo "ETV saturation public reproducibility run"
python3 --version
g++ --version | head -n 1

run_timed() {
  echo
  printf '+ '
  printf '%q ' "$@"
  echo
  if [ -x /usr/bin/time ]; then
    /usr/bin/time -f 'elapsed=%e s user=%U s sys=%S s peak_rss=%M KiB exit=%x' "$@"
  else
    time "$@"
  fi
}

run_timed g++ -O3 -std=c++17 code/signotope_dfs.cpp -o code/build/signotope_dfs
run_timed g++ -O3 -std=c++17 code/signotope_recursive.cpp -o code/build/signotope_recursive
run_timed ./code/build/signotope_dfs 3 4 5 6 7 8
run_timed ./code/build/signotope_recursive 8
run_timed python3 code/exact_arrangement.py
run_timed python3 code/audit_signotope_predicates.py
run_timed python3 code/test_case_ii_chord_orientation.py
run_timed python3 code/test_case_iv_regression.py

sha256sum code/exact_arrangement.py code/signotope_dfs.cpp code/signotope_recursive.cpp code/audit_signotope_predicates.py code/test_case_ii_chord_orientation.py code/test_case_iv_regression.py code/reproduce.sh > results/SOURCE_SHA256SUMS.txt
cat results/SOURCE_SHA256SUMS.txt
echo "Completed; output: $LOG"
