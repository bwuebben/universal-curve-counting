# Two gradings on the vanishing cycles of a genus-two double

Bernd Johannes Wuebben · Preprint · 23 December 2026 · 17 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/genus-two-double/) · [Zenodo](https://doi.org/10.5281/zenodo.25582945) · [First edition](https://doi.org/10.5281/zenodo.25582946)

Two classes of the same total degree on a genus-two double have different geometric origins. For general normal lines of degree one with canonical product and odd Euler characteristic, the perverse filtration separates them. Twisting the orientation by a nontrivial order-two local system from the determinant reduces the dimension after removing the Jacobian factor from ten to two.

The [nilpotent Higgs field calculation](../elementary_characters/) treats the diagonal specialization in arbitrary rank.

## Reproduction

The calculations use Python 3 and SymPy. Run the following commands from this directory. Check the hashes first because rebuilding the PDF can change its metadata.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B check.py
SOURCE_DATE_EPOCH=1798045200 latexmk -pdf -halt-on-error main.tex
```

See [rights](../RIGHTS.md).
