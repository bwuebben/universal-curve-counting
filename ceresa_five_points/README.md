# Five fixed points and the integral Ceresa cycle

Bernd Johannes Wuebben · Preprint · 1 January 2027

[Article, 10 pages](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/ceresa-five-fixed-points/) · [Zenodo](https://doi.org/10.5281/zenodo.25868501)

How can a cycle that vanishes with rational coefficients still have order six? The quartic y³ = x⁴ + 1 gives an example. On the smooth quartics y³ = x⁴ − 12x² + tx − 12, the cycle based at infinity has order nine.

## Reading the argument

Theorem 1.1 concerns any odd prime order automorphism with at least five fixed points. Section 2 detects the component of the primitive Abel–Jacobi image by taking the difference of two mixed periods. An equivariant homotopy lets us compute the periods on the cut surface. The four-point hyperelliptic example shows sharpness.

Theorem 1.2 gives the full order on Picard quartics with the point at infinity as origin. Section 3 compares the tripled normal function with the elliptic point of Laga and Shnidman. The lattice pairing, the height calculation and the degree-three isogeny enter separately.

The [companion paper](../jacobian_zero/) applies the order formula to integral second Chern classes. This paper is independent of that application.

## Rebuilding the paper

Run these commands in this directory with TeX Live and Latin Modern installed.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
~~~

[Rights](../RIGHTS.md)
