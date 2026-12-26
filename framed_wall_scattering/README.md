# From Bound States to Scattering Channels at a Fayet–Iliopoulos Wall

Bernd Johannes Wuebben · Preprint · 25 December 2026 · This version 26 December 2026

[Article, 61 pages](main.pdf) · [Analytical appendix, 196 pages](supplement/estimates.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/framed-wall-scattering/) · [Zenodo](https://doi.org/10.5281/zenodo.25664042) · [First edition](https://doi.org/10.5281/zenodo.25664043)

Two triplets of supersymmetric bound states have identical energy distributions after a sudden loss of binding. In framed U(2) quantum mechanics they escape in opposite directions in field space in the threshold limit. The disappearing states and their supercharge images determine the reflecting boundary conditions.

## Reading the argument

Start with the two measurements in §§1.1–1.3. Theorem 2.2 counts the states in the specified symmetry sector. Theorem 4.3 and the analytical appendix rule out the competing escape and identify the transverse state. Section 5 derives the two boundary conditions. Sections 6–8 construct the scattering waves and give the joint distribution of direction, speed and spin. Theorem 8.1 uses a long flight time as the initial level tends to zero. The results concern these channels of the framed model. The microscopic identification with wrapped membranes remains open.

The separate appendix begins with a guide to the estimates. Both PDFs belong to the same preprint and share a citation.

## Reproduction

Verify the checksums before rebuilding. The supplied figure can also be regenerated with `python3 plot_return.py` using SciPy and Matplotlib. The finite calculations use Python 3, SymPy and mpmath.

~~~sh
set -e
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
for f in check_*.py; do python3 -B "$f"; done
(
  cd supplement
  shasum -a 256 -c inputs.sha256
  shasum -a 256 -c checks.sha256
  python3 -B build.py
  latexmk -pdf -halt-on-error estimates.tex
  cd checks
  for f in check_*.py; do python3 -B "$f"; done
)
~~~

[Rights](../RIGHTS.md)
