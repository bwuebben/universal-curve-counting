# A Bethe Formula for the Stable-Pair Index in Families of Balanced Local Curves

Bernd Johannes Wuebben · Preprint · 27 December 2026 · This version 27 December 2026

[Article, 30 pages](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/stable-pair-bethe-families/) · [Zenodo](https://doi.org/10.5281/zenodo.25698846) · [Edition 1.0](https://doi.org/10.5281/zenodo.25698847)

What can change in a family of curves whose numerical stable-pair counts stay the same? We keep the curve fixed and vary its two normal lines, of equal degree and with product the canonical bundle. In degree one the index of a single fibre has lost all dependence on a normal character. Over the Picard variety the motion of a single Bethe root recovers the coefficient of the theta divisor.

## Reading the argument

Theorem 2.1 gives the Chern character on any smooth projective base in rational Chow with equivariant coefficients. For each diagram, derivatives of the flux and the handle weight determine the logarithm after division by the rank. Sections 4–6 derive this formula by localization. Sections 7–8 use the [generic correspondence](../adhm_abjm/) and identify the diagram labels when the order of expansion is reversed.

Theorem 3.1 concerns the sum over diagrams. On the square of a very general curve of genus at least four, a double pole detects the Faber–Pandharipande zero-cycle in every degree at least two. Sections 3.3–3.5 and 4.2 give a direct route to this conclusion. The calculation takes place in rational Chow, where a nonzero cycle can have zero cohomology class.

## Rebuilding the paper

Verify the supplied files before rebuilding from the LaTeX source.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
~~~

[Rights and terms for the JHEP files](../RIGHTS.md)
