# A sharp bound on normal degrees from the second variation of area

Bernd Johannes Wuebben · December 16, 2026 · Revised December 17, 2026 · Preprint

[Article](main.pdf) · [LaTeX](main.tex) · [Abstract and citation](https://bwuebben.github.io/papers/normal-degrees-area/) · [Zenodo](https://doi.org/10.5281/zenodo.25322596) · [Rights](../RIGHTS.md)

Two genus-three curves can have the same scalar potential in the second variation of area and different normal degrees. The connection accounts for the difference. Under holomorphic adjunction, complex linearity of the Hessian and the lower integral bound of Theorem 1.1, the integral of half the eigenvalue gap is at least $\pi$ times the absolute difference of the two degrees. Every prescribed pair of lines with canonical product occurs with equality on a compact target.

## Reproduction

Run the following commands from this directory with TeX Live and latexmk, Python 3.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
python3 -B checks/check_bounds.py
~~~

The supplied PDF is the release copy. Recompilation may change its creation metadata. The calculations test the curvature formulas, the two normalizations of the double-cover integral and the genus-three examples.
