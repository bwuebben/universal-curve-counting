#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
if command -v sage >/dev/null; then
 runner=(sage -python -B)
else
 runner=(python3 -B)
fi
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
"${runner[@]}" figures/code/two_boxes/check_two.py > "$out/two"
"${runner[@]}" figures/code/general_argument/check_pole_subtraction_form_n3.py 3 > "$out/three"
python3 - "$out" <<'PY'
from pathlib import Path
import ast, sys
d = Path(sys.argv[1])
two = [float(l.split()[-1]) for l in (d/'two').read_text().splitlines() if l.strip().startswith(('row (2):','row (1,1):'))]
three = (d/'three').read_text().splitlines()
def data(key):
    return [[float(x) for x in ast.literal_eval(l.split(':',1)[1])] for l in three if l.strip().startswith(key)]
claim, wrong = data('claim,'), data('control no monomial')
assert len(two)==6 and max(two)<1e-40, two
assert len(claim)==len(wrong)==3
assert all(len(row)==3 and max(row)<1e-24 for row in claim),claim
assert all(min(row[:2])>1e-8 for row in wrong),wrong
print("Maximum relative residuals at two and three boxes:",max(two),max(map(max,claim)))
print("Dropping the determinant monomial breaks both nonsingleton rows.")
PY
