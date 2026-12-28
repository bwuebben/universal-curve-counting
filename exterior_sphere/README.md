# Exterior Powers and Ordered Sphere Correlators in Three-Dimensional Mirror Symmetry

Bernd Johannes Wuebben · Preprint · 27 December 2026

[Article, 19 pages](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/exterior-sphere-correlators/) · [Zenodo](https://doi.org/10.5281/zenodo.25700959) · [Edition 1.0](https://doi.org/10.5281/zenodo.25700960)

At rank two, insert the trace of a matrix twice and the determinant of its conjugate once. Placing the determinant last gives ½. Placing it between the traces gives −½. How does the mirror theory reproduce both values using magnetic charges?

## Reading the argument

Theorem 2.1 compares the normalized two-point functions on the round three-sphere for any rank and any positive number of flavours at zero masses and Fayet–Iliopoulos parameters. Sections 3 and 4 follow a minor around the mirror necklace. The exterior power selects the colours carrying flux. Projection on two flags shifts the corresponding parameters in a spherical Rankin–Selberg integral.

For a single link, Theorem 5.1 compares every ordered product of exterior characters in both orientations with the corresponding product of monopole shifts. Equation (5.8) gives the example above. Section 6 identifies the operators. Sections 7 and 8 show why the two normalized functionals agree. Returning to zero total flux alone would retain spurious contributions in the example. Each colour must return to zero.

## Rebuilding the paper

Run these commands here with latexmk, pdfLaTeX and BibTeX installed. The build uses a separate directory.

~~~sh
shasum -a 256 -c SHA256SUMS
bash build.sh "$(mktemp -d)"
~~~

[Rights and terms for the JHEP files](../RIGHTS.md)
