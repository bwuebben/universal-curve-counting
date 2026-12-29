# What belongs to a curve? Curve Counting, Wrapped Membranes and the Fate of BPS States

Bernd Johannes Wuebben · Survey · 23 December 2026 · Revised 28 December 2026 · 37 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/what-belongs-to-a-curve/) · [Zenodo](https://doi.org/10.5281/zenodo.25583592) · [Fifth edition](https://doi.org/10.5281/zenodo.25735949) · [Fourth edition](https://doi.org/10.5281/zenodo.25735329) · [Third edition](https://doi.org/10.5281/zenodo.25667430) · [Second edition](https://doi.org/10.5281/zenodo.25635844) · [First edition](https://doi.org/10.5281/zenodo.25583593)

Can a bound particle and a continuum of scattering states give the same protected count? On two half-lines they give exactly the same answer at every positive time. For a genus-two curve, two spin-one triplets account for the entire genus-four term in one refinement. In a framed quantum model both triplets escape at threshold and four singlets stay bound.

The [introductory lecture](../curves_particles_and_symmetry/) places this example in the wider programme.

The survey compares the two gradings on vanishing cohomology with normalizable solutions of a Dirac equation. Section 9 follows the escaping states and the four surviving singlets to threshold. Deriving the same preparations for closed wrapped membranes remains open.

## Reproduction

The example calculations use Python 3, SymPy and mpmath. They test the heat equations, the boundary conditions on the rays, the flux derivative, the two-vacuum response and the sign of an ordered correlator. They check the disk terms, character identities and pencil arithmetic, as well as the singlet count and the normalization of the energy distribution. Run the following commands from this directory. Check the hashes first because rebuilding the PDF can change its metadata.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B check_examples.py
latexmk -pdf -halt-on-error main.tex
```

See the [programme guide](https://bwuebben.github.io/research/curves-particles-and-symmetry/) and [rights](../RIGHTS.md).
