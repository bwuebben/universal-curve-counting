# Area recovery, stable pairs, and the splitting of normal bundles

Bernd Johannes Wuebben · December 16, 2026 · Revised December 17, 2026 · Preprint

[Article](main.pdf) · [LaTeX](main.tex) · [Abstract and citation](https://bwuebben.github.io/papers/area-recovery-normal-bundles/) · [Zenodo](https://doi.org/10.5281/zenodo.25322552) · [Rights](../RIGHTS.md)

Cut a curve into patches and take one graph over each patch. Can cancellation along the cuts recover the area of the zero section? On a semistable rank-two bundle of canonical determinant, applying the test twice, with a prescribed local rotation of the output, characterizes holomorphic splitting. The graphs must stay in a common compact subset of the tube. For an acyclic bundle the same distinction appears in the Euler characteristic of the extremal stable-pair locus over twice the curve.

## Reproduction

Run the following commands from this directory with TeX Live and latexmk.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
~~~

The supplied PDF is the release copy. Recompilation may change its creation metadata.
