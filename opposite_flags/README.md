# Opposite flags for sheaves of multiplicity three on a local curve of genus two

Bernd Johannes Wuebben · Preprint · 30 December 2026 · This version 30 December 2026

[Article, 26 pages](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/opposite-flags-genus-two/) · [Zenodo](https://doi.org/10.5281/zenodo.25810723) · [Edition 2.0](https://doi.org/10.5281/zenodo.25810904)

Two orders of a flag construction on a general genus-two triple select the same 48 dimensions among 59 compactly supported classes visible in ordinary cohomology. With fixed degree-one determinant, polar orientation and rational three-torsion invariants, the construction uses Jacobian insertions and powers of the determinant class. After matching the lowest classes, the two parametrizations agree on 29 dimensions and differ by a sign on 19.

## Reading the argument

The pairing on the product of the Jacobians and the primitive polarization determine the change of parametrization. With the comparison and normalization in §9, the negative space is the limiting spectral cluster with coefficient ⅔. Reference W26c is [Small eigenvalues of the deformed Dolbeault Laplacian on centred Hilbert schemes](https://doi.org/10.5281/zenodo.25810719). See also the [balanced triple](../balanced_genus_two_triple/) and [compact lifts in multiplicity four](../quartic_supports/).

## Rebuilding the paper

Check the supplied files before rebuilding the article.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
~~~

[Rights](../RIGHTS.md)
