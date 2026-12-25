# Stable pairs on two elliptic curves meeting in a Calabi–Yau threefold

Bernd Johannes Wuebben · Preprint · 25 December 2026 · 11 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/rigid-elliptic-node/) · [Zenodo](https://doi.org/10.5281/zenodo.25635768) · [First edition](https://doi.org/10.5281/zenodo.25635769)

An elliptic family of stable pairs has ordinary Euler characteristic zero and Behrend-weighted count four. In a specified local Calabi–Yau threefold, two embedded points account for the difference. The discriminant of the two sheets detects the obstruction at each point.

The calculation checks the two gluing matrices, the limiting ideal, the matching equation, the double pole and the vertical multiplicity.

## Reproduction

Check the hashes before rebuilding the manuscript.

~~~sh
shasum -a 256 -c SHA256SUMS
uv run --no-project --with sympy python -B check_local.py
latexmk -pdf -halt-on-error main.tex
~~~

[Rights](../RIGHTS.md)
