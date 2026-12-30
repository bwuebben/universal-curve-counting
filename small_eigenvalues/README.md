# Small eigenvalues of the deformed Dolbeault Laplacian on centred Hilbert schemes

Bernd Johannes Wuebben · Preprint · 30 December 2026 · This version 30 December 2026

[Article, 20 pages](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/small-eigenvalues-hilbert-schemes/) · [Zenodo](https://doi.org/10.5281/zenodo.25810719) · [Edition 1.0](https://doi.org/10.5281/zenodo.25810720)

Weak confinement separates square-integrable harmonic forms on centred Hilbert schemes according to their ordinary Dolbeault classes. In middle antiholomorphic degree at the first weight where the class map loses injectivity, its rank counts the exact zeros and its nullity counts the eigenvalues of order t². The next eigenvalue is asymptotic to t. For three points and two exterior factors, eleven zeros remain and the other 48 modes split into five groups.

## Reading the argument

Zero lies in the essential spectrum before confinement. The limit of the rescaled resolvent in operator norm separates the low modes. The least squared norm of a primitive on expanding balls determines their leading coefficients. Compare the [ordinary class map](../ordinary_classes/) and the [reflection for opposite flags](../opposite_flags/).

## Rebuilding the paper

Check the supplied files before rebuilding the article.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
~~~

[Rights](../RIGHTS.md)
