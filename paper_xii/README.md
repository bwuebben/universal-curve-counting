# The homology of the space of super-rigid Cauchy–Riemann operators

Bernd Johannes Wuebben · December 16, 2026 · Revised December 19, 2026 · Preprint

[Article](main.pdf) · [LaTeX](main.tex) · [Abstract and citation](https://bwuebben.github.io/papers/homology-super-rigid-operators/) · [Zenodo](https://doi.org/10.5281/zenodo.25322587) · [Rights](../RIGHTS.md)

Cut the curve along disjoint circles and reglue the two lines by opposite phases. Varying one phase per cut gives a torus of super-rigid operators on a fixed bundle. These families keep the determinant operator fixed. Their homology classes can remain independent even when the determinant operator is allowed to vary. In genus four, degrees $(4,2)$ give rational Betti number lower bounds $8,27,48,42$ in degrees one through four. For two copies of the same square root of the canonical bundle, the even bounds persist. Inverting all phases reverses orientation in odd dimensions, so these particular odd classes vanish rationally.

## Reproduction

Run the following commands from this directory with TeX Live and latexmk, Python 3.

~~~sh
shasum -a 256 -c SHA256SUMS
latexmk -pdf -halt-on-error main.tex
python3 -B checks/compute_family.py
~~~

The supplied PDF is the release copy. Recompilation may change its creation metadata. The finite calculations check the exterior-power ranks and the mixed evaluation.
