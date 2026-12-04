#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p code/build results
LOG=results/reproduction.log
: > "$LOG"
exec > >(tee -a "$LOG") 2>&1

echo "ETV private package reproduction"
date -u '+UTC %Y-%m-%dT%H:%M:%SZ'
uname -a
python3 --version
g++ --version | head -n 1
free -h
df -h .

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

echo
sha256sum code/exact_arrangement.py code/signotope_dfs.cpp code/signotope_recursive.cpp code/audit_signotope_predicates.py code/test_case_ii_chord_orientation.py code/test_case_iv_regression.py code/reproduce.sh main.tex references.bib > results/SHA256SUMS
cat results/SHA256SUMS
echo "Completed; raw output: $LOG"
