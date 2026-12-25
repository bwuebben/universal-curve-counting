# Curves, Particles and Symmetry

Bernd Johannes Wuebben · Lecture · 23 December 2026 · Revised 25 December 2026 · 16 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/curves-particles-and-symmetry/) · [Zenodo](https://doi.org/10.5281/zenodo.25583590) · [Second edition](https://doi.org/10.5281/zenodo.25635845) · [First edition](https://doi.org/10.5281/zenodo.25583591)

Follow one of the twenty-seven lines on a cubic surface around a loop. The surface returns to its starting point, but the line may have changed places with another. This lecture asks what we can follow when the objects counted are curves in a threefold or particles made by wrapping a membrane.

The [mathematical survey](../what_belongs_to_a_curve/) works out the double-cover example.

Can we follow a particular particle as we follow a line on a cubic surface? The revised lecture asks what an identification of states must preserve. A genus-two example shows how two spaces with identical dimensions can give different answers after three applications of the same operation.

## Reproduction

The lecture is self-contained in one LaTeX file. Run the following commands from this directory. Check the hashes first because rebuilding the PDF can change its metadata.

```sh
shasum -a 256 -c SHA256SUMS

SOURCE_DATE_EPOCH=1798045200 latexmk -pdf -halt-on-error main.tex
```

See the [programme guide](https://bwuebben.github.io/research/curves-particles-and-symmetry/) and [rights](../RIGHTS.md).
