# The least second variation of area on branched covers

Bernd Johannes Wuebben · December 16, 2026 · Revised December 17, 2026 · Preprint

[Article](main.pdf) · [LaTeX](main.tex) · [Abstract and citation](https://bwuebben.github.io/papers/least-second-variation-covers/) · [Zenodo](https://doi.org/10.5281/zenodo.25322598) · [Rights](../RIGHTS.md)

Minimize the normal second variation of area over branched covers with the pullback area measure. For the smooth compatible deformations with holomorphic adjunction and complex-linear Hessian in Theorems 1.1 and 1.2, the best attainable order is quadratic for a split initial bundle and quartic for a nonsplit self-extension of a theta characteristic. In every other case, each sufficiently small positive parameter admits a cover of degree at most eight with a nonzero kernel.

## Reproduction

Run the following commands from this directory with TeX Live and latexmk, Python 3 and SymPy.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
python3 -B checks/check_quantitative_splitting.py
python3 -B checks/check_variational.py
~~~

The supplied PDF is the release copy. Recompilation may change its creation metadata. The checks cover algebraic identities, the six branch directions in genus two and the bitangent calculation for the Fermat quartic.
