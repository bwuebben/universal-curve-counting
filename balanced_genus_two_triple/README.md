# Vanishing cycles of a balanced genus-two triple

Bernd Johannes Wuebben · Preprint · 25 December 2026 · 21 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/balanced-genus-two-triple/) · [Zenodo](https://doi.org/10.5281/zenodo.25635791) · [First edition](https://doi.org/10.5281/zenodo.25635792)

Which classes on one family of triple curves reach the other family through their common origin? For the balanced genus-two triple, the invariant vanishing cohomology has dimensions 57, 59 and 57 according to the order of total and perverse degree. The middle 59 form the image of compactly supported in ordinary cohomology. The bigraded character agrees with the third normalized hook coefficient.

The symbolic calculation clears denominators and checks the character identity. The geometric upper bound on the image is proved separately in §5.

## Reproduction

Check the hashes before rebuilding the manuscript.

~~~sh
shasum -a 256 -c SHA256SUMS
uv run --no-project --with sympy python -B check_hook.py
latexmk -pdf -halt-on-error main.tex
~~~

[Rights](../RIGHTS.md)
