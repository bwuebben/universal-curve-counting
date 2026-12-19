# Formal vertex exchange in arbitrary framing rank

Bernd Johannes Wuebben · Preprint · 18 December 2026, revised 19 December 2026 · 15 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/framed-vertex-exchange/) · [Zenodo](https://doi.org/10.5281/zenodo.25426748) · [First edition](https://doi.org/10.5281/zenodo.25426749)

The quotient of a partition with empty core identifies two formal vertex series at each fixed point, in arbitrary framing rank. The proof keeps track of interactions between diagrams through a shared space of symmetric functions.

A pair of diagrams with two boxes gives the first puzzle in the introduction. On one side we count fillings of both diagrams. On the other we count fillings of one partition with a prescribed coloring. The [analytic companion](../hilbert_vertex_mirror/) explains what happens to the rank-one identity for meromorphic functions.

## Reproduction

Python 3.10 or later runs the exact checks for the examples, boundary labels and reconstruction of the cut. These calculations test finite cases of the proof. Run the following commands from this directory. Check the hashes first because rebuilding the PDF can change its metadata.

```sh
shasum -a 256 -c SHA256SUMS
bash check.sh
latexmk -pdf -halt-on-error main.tex
```

See [rights](../RIGHTS.md).
