# Refined stable pairs and nilpotent Higgs fields on local curves

Bernd Johannes Wuebben · Preprint · 23 December 2026 · 16 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/elementary-characters/) · [Zenodo](https://doi.org/10.5281/zenodo.25582943) · [First edition](https://doi.org/10.5281/zenodo.25582944)

Testing positivity on the generators of a nilpotent Higgs field retains a double curve that a test on the whole bundle would discard. In every rank and for every twist the normalized logarithmic count stabilizes in large degree. Another specialization of the same Laurent polynomial gives the normalized logarithm of the refined stable-pair series.

See also the [two gradings on a genus-two double](../genus_two_double/) and the [Dirac character formula](../dirac_hilbert_schemes/).

## Reproduction

The calculations use Python 3 and SymPy. Run the following commands from this directory. Check the hashes first because rebuilding the PDF can change its metadata.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B examples.py
SOURCE_DATE_EPOCH=1798045200 latexmk -pdf -halt-on-error main.tex
```

See [rights](../RIGHTS.md).
