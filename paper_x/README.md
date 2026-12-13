# Stable pairs over a triple curve and an obstruction to integral splitting

Bernd Johannes Wuebben · December 13, 2026 · Preprint. [Article](main.pdf) · [LaTeX](main.tex) · [Abstract and citation](https://bwuebben.github.io/papers/stable-pairs-triple-curve/) · [Rights](../RIGHTS.md)

Consider stable pairs in class $3[D]$ on a compact Weierstrass threefold with quadric section. The smooth curve $D$ has bidegree $(2,g+1)$ with $g\ge2$. At sheaf Euler characteristic $-5(g-1)+1$, first take the perverse sheaf of vanishing cycles on the oriented stable-pair space, then shifted vanishing cycles of the specified logarithmic support function, then restrict over $3D$. Theorems 1.2 and 1.3 concern this order of operations, the transported orientation and the general presentation of the normal line as a quotient of two degree-$(g-1)$ line bundles with product $\omega_D$.

* **Fibrewise contribution.** The exceptional restriction gives Euler weight $-2$ over every point of $D$. One-point enlargements account for the discriminant. Divisors with an actual simple pole account for its complement. In genus two the sum is $-48+52=4$.
* **Integral attachment.** On a surface through a distinguished pencil, adjunction to the punctured branch is an isomorphism. Its localization boundary has exact order three and zero stalk maps. No summand supported off that branch carries all the exceptional stalks.

This is a statement about a specified restriction. It leaves identification of an elementary factor, the full series and the fate of the torsion after integration open.

## Reproduction

Use Python 3, SageMath with SymPy, latexmk with pdfLaTeX, qpdf and Poppler. From this directory run

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py --render
~~~

For a plain build use `latexmk -pdf -halt-on-error main.tex`. Every input is local. The verifier checks the two manifests, reproduces each transcript, checks both example rows against the computations, compiles in a temporary directory, checks PDF syntax, cross-references, bibliography and URL inventory, then compares extracted text and optionally each rendered page at 120 dpi. Rendering depends on the local TeX, font and Poppler versions. The verifier preserves the supplied files.

The checked environment used Python 3.14.6, SageMath 10.9 with SymPy 1.14.0, latexmk 4.87, TeX Live 2026, qpdf 12.4.0 and Poppler 26.04.0.

## What the scripts check

| Script | Calculation |
|---|---|
| [Incidence](checks/check_incidence.py) | The two slope charts, pole Hessian at collisions, kernel coefficients, division by a moving quadratic, tangent relations, split versus triple roots and both meridian conventions. |
| [Vertical velocities](checks/check_vertical.py) | Exact residue calculations with monic polynomials, including multiple marks, isotropic evaluation, and the failure of a constant first-order extension. |
| [Comparison](checks/check_comparison.py) | The invariant cubic differential, pole residue, inverse Hessian at the corner, exceptional graph corrections, the two rank parities, and the numerical identities through genus 100. |

The auxiliary polynomial models test individual identities. The analytic continuation, comparison of actual sheaves, and identification of the localization boundary are proofs in the text. No computer algebra result replaces them.
