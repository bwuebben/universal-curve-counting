# Transverse deformations of stable pairs on spectral curves

Bernd Johannes Wuebben · Preprint · 29 December 2026 · This version 29 December 2026

[Article, 20 pages](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/transverse-spectral-pairs/) · [Zenodo](https://doi.org/10.5281/zenodo.25768234) · [Edition 1.0](https://doi.org/10.5281/zenodo.25768235)

Separate three branches of a curve in a third direction and project back to the surface. Which points can the projection still detect?

## Reading the argument

The opening example compares the two algebras at a triple point. For a general line bundle of degree one less than the genus on a fixed smooth curve, Theorem 1.1 gives the first length at which a pair on a reduced cyclic cubic can move with its projection fixed. Theorem 3.1 treats other cyclic orders. Section 4 counts the first equations and describes their families in higher genus.

Theorem 5.1 identifies the singular scheme of the full relative Hilbert scheme restricted to the cyclic equations at the first length. At a moving pole, the powers of the transverse field give a basis. Its mixed trace with the first coordinate produces a canonical differential. The evaluations used in the count force this differential to vanish.

Theorem 6.1 retains the projected cycle in the virtual calculation. Section 7 obtains the principal parts at roots of the two largest orders greater than one, including the integrated formula over the Picard variety. Compare the [leading polar coefficient](../spectral_cover_poles/) and the [crossing formula](../spectral_curve_crossing_formula/) for a cubic preserved by a half-turn.

## Rebuilding the paper

Check the supplied files before rebuilding the article.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
~~~

[Rights](../RIGHTS.md)
