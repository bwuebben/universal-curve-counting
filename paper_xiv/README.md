# Isolated pseudoholomorphic curves and the degrees of their normal lines

Bernd Johannes Wuebben · December 16, 2026 · Revised December 17, 2026 · Preprint

[Article](main.pdf) · [LaTeX](main.tex) · [Abstract and citation](https://bwuebben.github.io/papers/isolated-curves-normal-degrees/) · [Zenodo](https://doi.org/10.5281/zenodo.25322709) · [Rights](../RIGHTS.md)

Follow one pseudoholomorphic curve through a deformation from an acyclic Dolbeault normal operator. Isolation in degrees one and two through source genus $3g-1$, locally uniform at positive parameters, forces equal degrees in the positive comparison model of Theorem 1.1. The initial bundle is an extension of lines of those degrees. On a smooth quintic threefold that extension can be nonsplit even with fixed determinant.

## Reproduction

Run the following commands from this directory with TeX Live and latexmk, Python 3 and SymPy.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
python3 -B checks/check_fixed.py
python3 -B checks/check_higher_doubles.py
python3 -B checks/check_graph_euler.py
~~~

The supplied PDF is the release copy. Recompilation may change its creation metadata. The checks treat the phase cancellation, the determinant constraint and two independent evaluations of Euler numbers. They do not establish the analytic estimates.
