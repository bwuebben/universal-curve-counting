# Classes without compact lifts on a local curve of genus two

Bernd Johannes Wuebben · Preprint · 30 December 2026 · This version 30 December 2026

[Article, 15 pages](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/compact-lifts-genus-two/) · [Zenodo](https://doi.org/10.5281/zenodo.25810721) · [Edition 1.0](https://doi.org/10.5281/zenodo.25810725)

On a local curve of genus two, a compactly supported class on one branch of spectral cycles can fail to extend even when it vanishes at the central cycle. For general normal data this obstruction is absent at multiplicity three. At multiplicity four, with fixed degree-one determinant, polar orientation and rational four-torsion invariants, each branch has at least eighteen independent obstructions. They give Lefschetz strings of lengths eight, six and four on the associated graded for the perverse filtration.

## Reading the argument

The longest string comes from a plane of fibre products of double covers. A pairing of Prym classes across opposite axes detects the other two. The lower bound applies separately to each choice of line summand. Compare the [balanced triple](../balanced_genus_two_triple/) and [opposite flags](../opposite_flags/).

## Rebuilding the paper

Check the supplied files before rebuilding the article.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
~~~

[Rights](../RIGHTS.md)
