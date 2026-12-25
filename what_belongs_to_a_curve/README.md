# What belongs to a curve? Multiple covers, circle exchange and elementary states

Bernd Johannes Wuebben · Survey · 23 December 2026 · Revised 25 December 2026 · 24 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/what-belongs-to-a-curve/) · [Zenodo](https://doi.org/10.5281/zenodo.25583592) · [Second edition](https://doi.org/10.5281/zenodo.25635844) · [First edition](https://doi.org/10.5281/zenodo.25583593)

An isolated genus-two curve can have two moving families of double covers. Reversing one rotation subtracts two copies of the genus-four class. The support map separates two triplets of cohomology classes that the numerical count combines. What would identify them with bound states of two membranes?

The [introductory lecture](../curves_particles_and_symmetry/) places this example in the wider programme.

Which contributions of a moving double belong to the original curve? The revised survey follows the determinant action through the perverse filtration, compares the double with a triple and explains how an elliptic family of Euler characteristic zero can contribute four.

## Reproduction

The example calculations use Python 3 and SymPy. They check the disk terms, character identities and pencil arithmetic. Run the following commands from this directory. Check the hashes first because rebuilding the PDF can change its metadata.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B check_examples.py
SOURCE_DATE_EPOCH=1798045200 latexmk -pdf -halt-on-error main.tex
```

See the [programme guide](https://bwuebben.github.io/research/curves-particles-and-symmetry/) and [rights](../RIGHTS.md).
