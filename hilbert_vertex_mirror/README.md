# Mirror symmetry for vertex functions of the Hilbert scheme of points in the plane

Bernd Johannes Wuebben · Preprint · 19 December 2026 · 8 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/hilbert-vertex-mirror/) · [Zenodo](https://doi.org/10.5281/zenodo.25426756) · [First edition](https://doi.org/10.5281/zenodo.25426757)

The mirror map for the bare quasimap vertices of the Hilbert scheme acts by a triangular matrix of elliptic stable envelopes. Already for two points the meromorphic identity mixes the two partitions.

The proof estimates a single Laurent coefficient at a time. This allows the Taylor radius in the degree variable to decrease with the order of expansion. The [formal companion](../framed_vertex_exchange/) treats arbitrary framing rank.

## Reproduction

Use Python 3.10 or later and either SageMath or the Python package mpmath. The numerical checks compare two and three boxes and test what happens when the determinant monomial is omitted. The proof of the meromorphic identity is in the paper. Run the following commands from this directory. Check the hashes first because rebuilding the PDF can change its metadata.

```sh
shasum -a 256 -c SHA256SUMS
bash check.sh
latexmk -pdf -halt-on-error main.tex
```

See [rights](../RIGHTS.md).
