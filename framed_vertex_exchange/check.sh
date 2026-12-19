#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -B figures/code/examples.py | diff -u evidence/examples.txt -
python3 -B figures/code/proof/check_boundary.py | diff -u evidence/boundary_checks.txt -
(
 for pair in '4 1' '4 3' '3 5' '5 2'; do
   set -- $pair
   python3 -B figures/code/proof/check_cut_reconstruction.py -M "$1" -r "$2"
 done
 python3 -B figures/code/proof/check_cut_reconstruction.py -M 6 --cuts-only
) | diff -u evidence/cut_checks.txt -
echo "Framed vertex checks passed."
