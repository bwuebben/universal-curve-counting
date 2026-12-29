# Curves, Particles and Symmetry

Bernd Johannes Wuebben · Lecture · 23 December 2026 · Revised 28 December 2026 · 18 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/curves-particles-and-symmetry/) · [Zenodo](https://doi.org/10.5281/zenodo.25583590) · [Fourth edition](https://doi.org/10.5281/zenodo.25735322) · [Third edition](https://doi.org/10.5281/zenodo.25667432) · [Second edition](https://doi.org/10.5281/zenodo.25635845) · [First edition](https://doi.org/10.5281/zenodo.25583591)

How much of the identity of a geometric object survives its passage into physics? Follow one of the twenty-seven lines on a cubic surface, then try to identify a state of a curve counted twice. In a framed model the energy of an escaping wave cannot tell us which triplet was prepared. Its direction in field space can.

The [mathematical survey](../what_belongs_to_a_curve/) works out the double-cover example.

In the first experiment, apply the same operation three times to a class on a double curve. In the second, choose a state without telling the observer which one you prepared. How much can the observer discover after you turn off the binding?

## Reproduction

The lecture is self-contained in one LaTeX file. Run the following commands from this directory. Check the hashes first because rebuilding the PDF can change its metadata.

```sh
shasum -a 256 -c SHA256SUMS

latexmk -pdf -halt-on-error main.tex
```

See the [programme guide](https://bwuebben.github.io/research/curves-particles-and-symmetry/) and [rights](../RIGHTS.md).
