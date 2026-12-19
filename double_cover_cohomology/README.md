# Virtual classes of double covers of a genus-two curve on quintic threefolds

Bernd Johannes Wuebben · Preprint · 19 December 2026 · 24 pages

[Manuscript](main.pdf) · [Abstract and citation](https://bwuebben.github.io/papers/quintic-double-covers/) · [Zenodo](https://doi.org/10.5281/zenodo.25418542) · [First edition](https://doi.org/10.5281/zenodo.25418543)

Four smooth quintics contain the same smooth genus-two curve of degree five with a common second infinitesimal neighbourhood. Exactly two finite double covers of arithmetic genus four admit a first-order normal displacement. By changing the cubic terms along the curve we can give either point multiplicity one or two independently. The resulting virtual degrees of the finite-cover components are 2, 3, 3 and 4. The two cycles of degree three can differ in rational Chow. These are contributions of individual components of stable maps. The total Gromov–Witten invariant stays fixed under deformation.

## Reproduction

Run the following commands from this directory. The first verifies the distributed files. The two Python scripts check finite calculations in the local models, using SymPy 1.14.0. The geometric arguments are in the manuscript.

```sh
shasum -a 256 -c SHA256SUMS
uv run --no-project --with sympy==1.14.0 python -B figures/code/compute_virtual.py | diff -u evidence/virtual.txt -
uv run --no-project --with sympy==1.14.0 python -B evidence/check_cohomology.py | diff -u evidence/cohomology.txt -
latexmk -pdf -halt-on-error main.tex
```

Rebuilding can change the PDF metadata. See [rights](../RIGHTS.md).
