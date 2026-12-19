# The signature of the space of double covers and the trace of the deck involution

Bernd Johannes Wuebben · Preprint · 19 December 2026 · 9 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/branch-zero-cycles/) · [Zenodo](https://doi.org/10.5281/zenodo.25426761) · [First edition](https://doi.org/10.5281/zenodo.25426762)

The normalized signature and the normalized deck trace give the same zero-cycle in rational Chow. A theta characteristic gives an explicit representative, and a degree-zero twist shows why the restriction on insertions matters.

The formula sums all square roots over doubled subdivisors of an effective theta characteristic, with multiplicities. The proof takes a logarithm for the addition of divisors on symmetric powers. See also the [compact quintic examples](../double_cover_cohomology/).

## Reproduction

Python 3.10 or later reproduces the exact connected coefficients and the finite expansions of the series. The Chow argument is in the paper. Run the following commands from this directory. Check the hashes first because rebuilding the PDF can change its metadata.

```sh
shasum -a 256 -c SHA256SUMS
bash check.sh
latexmk -pdf -halt-on-error main.tex
```

See [rights](../RIGHTS.md).
