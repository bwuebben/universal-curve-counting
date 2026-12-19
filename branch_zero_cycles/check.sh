#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -B figures/code/check_spin_cycles.py | diff -u evidence/connected.txt -
python3 -B figures/code/full_logarithm.py | diff -u evidence/series.txt -
echo "Chow checks passed."
