# Higher direct images under Hilbert–Chow and positivity of hook polynomials

Bernd Johannes Wuebben · Preprint · 25 December 2026 · 11 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/hilbert-chow-hooks/) · [Zenodo](https://doi.org/10.5281/zenodo.25635759) · [First edition](https://doi.org/10.5281/zenodo.25635760)

When points collide, which products of coherent classes extend across the diagonal? Once extension holds for shorter lengths, the only possible defect is the kernel of forgetting punctual support. It contributes positively to the logarithm of the hook series. The rank-three Hitchin comparison settles the boundary case at three points.

The scripts check permutation signs, the three-point chart and the rank-three specialization at genus two.

## Reproduction

Check the hashes before rebuilding the manuscript.

~~~sh
shasum -a 256 -c SHA256SUMS
uv run --no-project --with sympy python -B check_signs.py
uv run --no-project --with sympy python -B check_three.py
latexmk -pdf -halt-on-error main.tex
~~~

[Rights](../RIGHTS.md)
