# What belongs to a curve? Multiple covers, circle exchange and elementary states

Bernd Johannes Wuebben · Survey · 23 December 2026 · Revised 28 December 2026 · 29 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/what-belongs-to-a-curve/) · [Zenodo](https://doi.org/10.5281/zenodo.25583592) · [Fourth edition](https://doi.org/10.5281/zenodo.25735329) · [Third edition](https://doi.org/10.5281/zenodo.25667430) · [Second edition](https://doi.org/10.5281/zenodo.25635844) · [First edition](https://doi.org/10.5281/zenodo.25583593)

The doubles of an isolated genus-two curve move in two families. Their signed contribution reappears in two spin-one triplets. Three multiplications test the proposed identification of classes with states. A framed quantum model lets us ask whether a measurement can recover a chosen one-cycle.

The [introductory lecture](../curves_particles_and_symmetry/) places this example in the wider programme.

The survey compares the two gradings on vanishing cohomology with normalizable solutions of a Dirac equation. Section 7 follows the escaping states and the four surviving singlets to threshold. Deriving the same preparations for closed wrapped membranes remains open.

## Reproduction

The example calculations use Python 3 and SymPy. They check the disk terms, character identities and pencil arithmetic, as well as the singlet count and the normalization of the energy distribution. Run the following commands from this directory. Check the hashes first because rebuilding the PDF can change its metadata.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B check_examples.py
latexmk -pdf -halt-on-error main.tex
```

See the [programme guide](https://bwuebben.github.io/research/curves-particles-and-symmetry/) and [rights](../RIGHTS.md).
