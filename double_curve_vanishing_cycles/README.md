# Behrend functions and vanishing cycles for one curve on four quintic threefolds

Bernd Johannes Wuebben · Preprint · 19 December 2026 · 23 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/behrend-four-quintics/) · [Zenodo](https://doi.org/10.5281/zenodo.25419678) · [First edition](https://doi.org/10.5281/zenodo.25419679)

Four smooth quintics agree through second order along one genus-two curve. The two rows on page 2 show how the Behrend weights of two stable bundles recover the ordered lengths of two Hilbert scheme points. The weights are taken in the ambient moduli schemes of stable sheaves. For lengths two and two, Theorem 1.2 identifies the summand fixed by the cube of twisted monodromy with the Calabi–Yau orientation. Its hypercohomology has dimension 768 over the complex numbers. Computing the remaining summands on the compact component is open.

The [companion on double covers](../double_cover_cohomology/) studies the virtual classes of stable maps in this family.

## Reproduction

The manuscript builds with pdfLaTeX. The scripts check the numerical consequences of the critical chart and the decomposition on the divisor. The geometric arguments are in the article. Run these commands from this directory before modifying the files.

```sh
shasum -a 256 -c SHA256SUMS
uv run --no-project --with sympy==1.14.0 python -B evidence/check.py | diff -u evidence/checks.txt -
uv run --no-project --with sympy==1.14.0 python -B evidence/check_cone.py
latexmk -pdf -halt-on-error main.tex
```

The four generic Behrend weights in the second check are 7, 9, 9 and 11. Rebuilding can change the PDF metadata. See [rights](../RIGHTS.md).
