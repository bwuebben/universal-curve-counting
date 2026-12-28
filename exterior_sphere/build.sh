#!/bin/bash
set -eu
export TZ=UTC
export SOURCE_DATE_EPOCH=1798394400
export FORCE_SOURCE_DATE=1
out=$1
mkdir -p "$out"
cp ./*.tex jheppub.sty JHEP.bst references.bib "$out/"
cd "$out"
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
