# Four Bound States at a Fayet–Iliopoulos Wall in Supersymmetric U(2) Quantum Mechanics

Bernd Johannes Wuebben · Preprint · 26 December 2026 · This version 27 December 2026

[Article, 49 pages](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/four-bound-states-fi-wall/) · [Zenodo](https://doi.org/10.5281/zenodo.25700163) · [Edition 1.0](https://doi.org/10.5281/zenodo.25700164)

Which states remain bound when the Fayet–Iliopoulos parameter goes to zero? In the massless framed U(2) model with one real vector scalar and no determinant source, six states escape and four remain normalizable. After a sudden switch all ten have the same mean energy. For the four survivors increasingly rare outcomes account for that mean.

## Reading the argument

Theorem 2.1 gives the count, representations and convergence of the ground spaces. Section 3 describes the energy measurement and a detector in a fixed ball. Appendix A establishes the count at positive parameter using the [resolved Dirac kernel](../dirac_hilbert_schemes/).

Sections 4–6 prove survival and exhaustion. The [earlier scattering article](../framed_wall_scattering/main.pdf) and its [analytical appendix](../framed_wall_scattering/supplement/estimates.pdf) are I and S. Appendices B–D examine the moving oscillator, the current across a collision and possible loss of probability at intermediate scales. Section 7 relates the four states to cycles on a marked genus-two curve using a calibrated preparation. The framing is present at zero parameter.

## Rebuilding the paper

Run these commands in this directory with latexmk, pdfLaTeX, BibTeX and Poppler installed. The script prints the path to a separate build directory.

~~~sh
shasum -a 256 -c SHA256SUMS
bash build.sh
~~~

[Rights and terms for the JHEP files](../RIGHTS.md)
