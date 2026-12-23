# Integral labels and vanishing periods on the degree-six del Pezzo mirror

Bernd Johannes Wuebben · Preprint · 23 December 2026 · 16 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/del-pezzo-periods/) · [Zenodo](https://doi.org/10.5281/zenodo.25582952) · [First edition](https://doi.org/10.5281/zenodo.25582953)

Two minima of the degree-six del Pezzo mirror have identical scalar periods. An odd divisor distinguishes the two contractions to the plane. The periods determine a stability wall for point sheaves on the zero section of the canonical bundle. Quotients of these sheaves recover the contracted curves.

## Reproduction

The calculations use the Python 3.10 standard library. Run the following commands from this directory. Check the hashes first because rebuilding the PDF can change its metadata.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B checks.py
SOURCE_DATE_EPOCH=1798045200 latexmk -pdf -halt-on-error main.tex
```

See [rights](../RIGHTS.md).
