# Hitchin cohomology and Dirac kernels on the Hilbert scheme of three points

Bernd Johannes Wuebben · Preprint · 24 December 2026 · 56 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/hitchin-dirac-three-points/) · [Zenodo](https://doi.org/10.5281/zenodo.25612907) · [First edition](https://doi.org/10.5281/zenodo.25612908)

A character can tell us that a representation occurs seven times. Which harmonic form corresponds to a given cohomology class? In genus two, the same relation among eight candidates gives the seven copies on both sides. The comparison identifies perverse graded Hitchin cohomology with square-integrable Dirac kernels at positive level and proves Carlsson–Rodriguez-Villegas positivity in rank three for every genus and puncture type.

On the curve we take three-torsion invariants for fixed determinant of degree −1 and trace-free fields with prescribed nilpotent residue closures. On the plane we use the centred Hilbert scheme at positive real and zero complex quotient level. Theorem 1.1 gives the two isomorphisms. Theorem 2.1 characterizes the coherent quotient independently of the analysis. For the unmarked analytic inputs to Proposition 9.1 see [Square-integrable Dirac kernels on centred Hilbert schemes](../dirac_hilbert_schemes/).

## Reproduction

Check the hashes before rebuilding. Run these commands in this directory.

```sh
shasum -a 256 -c SHA256SUMS
uv run --no-project --with python-flint==0.9.0 --with sympy==1.14.0 python -B verify_relations.py
latexmk -pdf -halt-on-error main.tex
```

The calculation reproduces the relations in degrees twelve and thirteen by restriction to fixed families and by Laurent expansion in the plane charts. In the printed words, `x` denotes the marked root ξ. Compare Theorem 12.1 and Proposition 12.2. The coefficient of `xSTR` normalizes the relation whose image defines the seven triplets.

[Rights](../RIGHTS.md)
