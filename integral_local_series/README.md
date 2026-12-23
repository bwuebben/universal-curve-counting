# Integral generators and the normal weights of local curves

Bernd Johannes Wuebben · Preprint · 23 December 2026 · 13 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/integral-local-series/) · [Zenodo](https://doi.org/10.5281/zenodo.25582941) · [First edition](https://doi.org/10.5281/zenodo.25582942)

For a local curve of genus at least two, integrality forces opposite circle weights but allows unequal normal degrees. Reflection symmetry of the refined weights at any one multiplicity greater than one detects equality of the degrees.

## Reproduction

The scalar calculations use SageMath. Run the following commands from this directory. Check the hashes first because rebuilding the PDF can change its metadata.

```sh
shasum -a 256 -c SHA256SUMS
sage -python scalar.py
SOURCE_DATE_EPOCH=1798045200 latexmk -pdf -halt-on-error main.tex
```

See [rights](../RIGHTS.md).
