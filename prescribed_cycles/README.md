# Stable pairs over prescribed cycles on local surfaces

Bernd Johannes Wuebben · Preprint · 23 December 2026 · 21 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/prescribed-cycles/) · [Zenodo](https://doi.org/10.5281/zenodo.25582949) · [First edition](https://doi.org/10.5281/zenodo.25582950)

On the plane blown up at ten very general points, the third stable pair count over doubles of members of a genus-two pencil is 2. The whole doubled class gives 322. A formula for prescribed cycles with nodal support on a local surface records the interaction of the two branches at each node.

## Reproduction

The calculations use the Python 3.10 standard library. Run the following commands from this directory. Check the hashes first because rebuilding the PDF can change its metadata.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B check.py
python3 -B check_pencil.py
SOURCE_DATE_EPOCH=1798045200 latexmk -pdf -halt-on-error main.tex
```

See [rights](../RIGHTS.md).
