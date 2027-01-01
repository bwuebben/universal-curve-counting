# The tautological ring of a Jacobian from one zero in stable-pair theory

Bernd Johannes Wuebben · Preprint · 29 December 2026 · Revised 1 January 2027

[Article, 43 pages](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/jacobian-stable-pair-zero/) · [Zenodo](https://doi.org/10.5281/zenodo.25766668)

Embed a curve in its Jacobian and apply inversion. The two images have the same cohomology class. Can a count of curves in a threefold tell them apart?

## Reading the argument

Theorem 1.1 recovers the pointed tautological ring from one zero and inversion. The zero is taken modulo top codimension. Its homogeneous coefficients generate the ring in full rational Chow. Section 1.4 works through the first two coefficients. On the given abelian variety, the divisor coefficient recovers the curve by Torelli. In genus at least three the codimension-two coefficient recovers the Abel curve class by Theorem 10.1.

Marking one point in the count gives a weight before intersection and integration. Section 9 proves Theorem 1.2. A torsion-free sheaf with that Chern character exists exactly when the pointed Ceresa cycle vanishes in rational Chow.

Theorem 1.4 asks for the order of the second Chern class discrepancy for rank-one torsion-free sheaves. For a pointed Ceresa cycle of finite order n the minimum on the pencil is n/gcd(n, 2). Sections 12–15 prove the exact criterion on the Picard pencil and use [Five fixed points and the integral Ceresa cycle](../ceresa_five_points/), Theorem 1.2, to count the parameters.

## Rebuilding the paper

Run these commands in this directory with TeX Live and Latin Modern installed.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
~~~

[Rights](../RIGHTS.md)
