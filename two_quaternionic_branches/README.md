# Absence of Normalizable Ground States in a Model with Two Quaternionic Branches

Bernd Johannes Wuebben · Preprint · 26 December 2026 · This version 26 December 2026

[Article, 14 pages](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/two-quaternionic-branches/) · [Zenodo](https://doi.org/10.5281/zenodo.25664885) · [First edition](https://doi.org/10.5281/zenodo.25664886)

Two branches of classical vacua each carry a transverse supersymmetric ground state away from their intersection. In a four-supercharge model on two quaternions the full Hamiltonian has essential spectrum beginning at zero. No square-integrable ground state survives, even in the rotation-invariant sector.

## Reading the argument

Theorem 1.1 specifies the spectral conclusion on the full flat space. Sections 2–3 give the symmetry, the parallel transverse vacuum and the escaping packets. Section 4 proves rapid decay on both branches. In §5 restriction to the branches detects the residual polynomial classes and yields a smooth primitive of polynomial growth.

## Reproduction

Verify the checksums before rebuilding. Use Python 3 with NumPy and SymPy for the finite checks on the Clifford action, vacuum transport and the polynomial complex.

~~~sh
set -e
shasum -a 256 -c SHA256SUMS
for f in check_*.py; do python3 -B "$f"; done
latexmk -pdf -halt-on-error main.tex
~~~

[Rights](../RIGHTS.md)
