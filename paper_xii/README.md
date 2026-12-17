# The homology of the space of super-rigid Cauchy–Riemann operators

Bernd Johannes Wuebben · December 16, 2026 · Revised December 17, 2026 · Preprint

[Article](main.pdf) · [LaTeX](main.tex) · [Abstract and citation](https://bwuebben.github.io/papers/homology-super-rigid-operators/) · [Zenodo](https://doi.org/10.5281/zenodo.25322587) · [Rights](../RIGHTS.md)

A family can twist two normal lines in opposite directions while leaving the determinant equation fixed. A Pontryagin class of the cokernels on double covers detects the resulting rational homology classes in the space of operators injective on all covers, before taking a gauge quotient. In genus four, degrees $(4,2)$ give lower bounds $8,27,48,42$ in dimensions one through four. For $(3,3)$ the even bounds persist and the particular odd tori vanish rationally.

## Reproduction

Run the following commands from this directory with TeX Live and latexmk, Python 3.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
python3 -B checks/compute_family.py
~~~

The supplied PDF is the release copy. Recompilation may change its creation metadata. The finite calculations check the exterior-power ranks and the mixed evaluation.
