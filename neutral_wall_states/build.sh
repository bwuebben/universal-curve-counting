#!/bin/bash
# Run with bash build.sh [empty output directory]. No existing build products are inputs.
set -euo pipefail
umask 077
cd "$(dirname "$0")"
src="$PWD"
dest="${1:-$(mktemp -d)}"
mkdir -p "$dest"
if [ -n "$(ls -A "$dest")" ]; then echo "Choose an empty output directory" >&2; exit 1; fi
cp ./*.tex references.bib jheppub.sty JHEP.bst "$dest/"
cd "$dest"
export SOURCE_DATE_EPOCH=1798343400 FORCE_SOURCE_DATE=1 TZ=UTC LC_ALL=C
latexmk -norc -pdf -halt-on-error -interaction=nonstopmode main.tex > build.log || { tail -60 build.log; exit 1; }
if grep -Ei 'Overfull|Underfull|undefined|multiply defined|Rerun to|Missing character|^!' main.log; then exit 1; fi
if grep '^Warning--' main.blg; then exit 1; fi
pdftotext -layout main.pdf reading.txt
if grep -n '??' reading.txt; then exit 1; fi
shasum -a 256 *.tex references.bib jheppub.sty JHEP.bst main.bbl main.pdf > SHA256SUMS
pdfinfo main.pdf | grep -E 'Pages|Page size'
grep -i ' Warning:' main.log || :
tail -1 SHA256SUMS
echo "$PWD"
