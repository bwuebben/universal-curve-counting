# A stability threshold for Bagger–Lambert matter and the vanishing of transfer powers

Bernd Johannes Wuebben · Preprint · 30 December 2026 · This version 30 December 2026

[Article, 15 pages](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/bagger-lambert-stability/) · [Zenodo](https://doi.org/10.5281/zenodo.25810722) · [Edition 1.0](https://doi.org/10.5281/zenodo.25810726)

The four-colour Bagger–Lambert matter Hamiltonian at one site is bounded below exactly when the quadratic coefficient ν is at least the coupling λ. With the full Yukawa interaction, the resolvent is noncompact at equality and the heat operator is trace class above it. On a fixed finite graph with the specified splitting and cutoffs, a subcritical vertex forces every bounded scalar normalization of the gauge-projected transfer powers to converge strongly to zero at fixed positive time.

## Reading the argument

Near a rank-two matrix, twelve transverse oscillators compete with the energy of eight occupied fermion modes. Theorem 1.1 gives a global lower bound at the critical value. The finite graph application assumes a specific symmetric splitting and a separate equivariant auxiliary propagator. It leaves the continuum theory open.

## Rebuilding the paper

Check the supplied files before rebuilding the article.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
~~~

[Rights](../RIGHTS.md)
