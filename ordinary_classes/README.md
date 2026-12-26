# Square-integrable harmonic forms with zero ordinary class on Hilbert schemes of points

Bernd Johannes Wuebben · Preprint · 26 December 2026 · 21 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/ordinary-classes-hilbert-schemes/) · [Zenodo](https://doi.org/10.5281/zenodo.25665484) · [First edition](https://doi.org/10.5281/zenodo.25665485)

How can a nonzero square-integrable harmonic form be exact in ordinary Dolbeault cohomology? Separate a point from the others. A constant tensor on the plane of relative motion has infinite norm. The derivative of a cutoff applied to the product of this tensor with a harmonic form on the remaining points is square-integrable. After harmonic projection, a period on a large three-sphere recovers the constant.

Theorem 1.1 identifies the kernel at the first weight where injectivity fails. Theorem 1.2 gives the class map in every weight for three points and two exterior factors. Both use the complete quotient metric at positive real and zero complex level with no determinant twist.

## Reproduction

Check the released files before rebuilding. The two calculations use the Python standard library. The first tests the cell weight bounds on 6,380 pairs of diagrams and exterior multiplicities through length 18. The second computes the raising operator on the cyclic chart by direct differentiation.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B cells.py
python3 -B rotation.py
latexmk -pdf -halt-on-error main.tex
~~~

[Rights](../RIGHTS.md)
