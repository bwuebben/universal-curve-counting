# The tautological ring of a Jacobian from one zero in stable-pair theory

Bernd Johannes Wuebben · Preprint · 29 December 2026 · This version 29 December 2026

[Article, 28 pages](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/jacobian-stable-pair-zero/) · [Zenodo](https://doi.org/10.5281/zenodo.25766668) · [Edition 1.0](https://doi.org/10.5281/zenodo.25766669)

Embed a curve in its Jacobian and apply inversion. The two images have the same cohomology class. Can counting curves in a threefold detect the difference between them?

## Reading the argument

Theorem 1.1 recovers the pointed tautological ring from a single zero and inversion, for a smooth pointed complex projective curve of genus at least two. Section 1.4 works out genus three. Section 2 explains why coefficients below top codimension suffice to generate the ring in full rational Chow.

Where the cubic count and the lower product agree, their slopes can still differ. Sections 5 and 6 compute this difference by marking a point of the intersection of the zero section and its double. Section 7 distinguishes a single column of height three from two shorter columns of the same total length. The two calculations give the displacement of the zero in Section 8. For a very general curve of genus at least three, Proposition 8.2 identifies the Ceresa obstruction to representing the weight by the Chern character of a torsion-free sheaf.

## Rebuilding the paper

Check the supplied files before rebuilding the article.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
~~~

[Rights](../RIGHTS.md)
