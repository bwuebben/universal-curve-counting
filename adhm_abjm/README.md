# A Correspondence between ADHM and ABJM Bethe Vacua

Bernd Johannes Wuebben · Preprint · 27 December 2026 · This version 27 December 2026

[Article, 29 pages](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/adhm-abjm-bethe-vacua/) · [Zenodo](https://doi.org/10.5281/zenodo.25692891) · [Edition 1.0](https://doi.org/10.5281/zenodo.25692892)

How can one list of gauge holonomies determine two unordered lists? For generic matter characters at each fixed rank, the one-flavour ADHM and level-one ABJM Bethe equations have as many regular vacua as there are partitions of the rank. Theorem 2.2 gives inverse maps of the full generic regular fibres. With the same choice of signs they preserve the handle weight and three flux operators. At fixed genus the common flux differences have index two on the ABJM side.

## Reading the argument

Sections 2 and 3 recover both spectra from a rank-one matrix relation. Sections 4 and 5 compare the signed weights and specify the background dictionary. Section 6 bounds the number of solutions before using the map. Section 7 lifts the diagrams and shows why no component is missed by the spectral construction. In rank two, sections 8 and 9 identify the two factors of the degree-two modified stable-pair index on a fixed general balanced local curve. The count concerns regular solutions at generic parameters. It leaves the singular localization contour and the normalizability of states open.

## Reproduction

Check the supplied files before rebuilding. The three Python programs use only the standard library. They test finite instances of the leading Schur coefficient, the conversion of flux conventions and the change of square roots, respectively. The proofs in the article apply in arbitrary rank.

~~~sh
set -e
shasum -a 256 -c SHA256SUMS
python3 -B leading.py
python3 -B phases.py
python3 -B lift.py
latexmk -pdf -halt-on-error main.tex
~~~

[Rights and terms for the JHEP files](../RIGHTS.md)
