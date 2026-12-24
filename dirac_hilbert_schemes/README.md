# Square-integrable Dirac kernels on centred Hilbert schemes and positivity of hook polynomials

Bernd Johannes Wuebben · Preprint · 23 December 2026 · 25 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/dirac-hilbert-schemes/) · [Zenodo](https://doi.org/10.5281/zenodo.25582954) · [First edition](https://doi.org/10.5281/zenodo.25582955)

An equivariant fixed point sum for two points can come entirely from free motion at infinity. For any number of points at positive resolution level, a plethystic logarithm isolates the square-integrable Dirac kernel. Its character gives unpunctured hook positivity with independent Laurent variables.

For the counting interpretation of the diagonal specialization see [Refined stable pairs and nilpotent Higgs fields on local curves](../elementary_characters/).

For the comparison with perverse graded intersection cohomology and the extension to marked points see [Hitchin cohomology and Dirac kernels](../hitchin_dirac_three_points/).

## Reproduction

The calculations use the Python 3.10 standard library. Run the following commands from this directory. Check the hashes first because rebuilding the PDF can change its metadata.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B checks.py
SOURCE_DATE_EPOCH=1798045200 latexmk -pdf -halt-on-error main.tex
```

See [rights](../RIGHTS.md).
