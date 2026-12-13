# Derived indecomposables for Hilbert schemes of points on locally planar curves

Bernd Johannes Wuebben · December 2026. [Article](main.pdf) · [LaTeX](main.tex) · [Rights](../RIGHTS.md)

## Reproduction

Use Python 3, SageMath (tested with 10.9), TeX Live with latexmk and pdfLaTeX, qpdf, and Poppler with pdfinfo, pdftotext and pdftoppm. From this directory run

    shasum -a 256 -c SHA256SUMS
    shasum -a 256 -c SOURCE.sha256
    python3 verify.py --render

The verifier copies only the listed article sources and scripts to an empty temporary directory. It compares each calculation byte for byte with the transcript supplied here. It then runs `latexmk -pdf -halt-on-error main.tex`, checks the log and the citation and bibliography sets, compares embedded URL targets with the source, checks both PDFs with qpdf, compares the extracted text and compares each page rendered at 120 dpi by the same renderer. A URL check verifies destinations in the document. It does not test a remote server. A different TeX Live or font version may change layout. The mathematical arguments do not rely on the finite tests.

To replay just one calculation, change directory to [checks](checks) and select a script from the table. For example,

    python3 -B check_threshold.py | diff -u threshold_results.txt -
    sage -python check_incidence.py | diff -u incidence_results.txt -

| Script | Runner | Independent comparison or control |
|---|---|---|
| check_node.py | Python | Full partition sums, including changing the conormal character |
| check_threshold.py | Python | Exact lift systems for symmetric powers, including the false splittings obtained on retaining only the mean relation |
| check_geometry.py | Sage | The exceptional collision coefficient, Koszul signs, changes of equation and coordinates, pair nilpotence |
| check_incidence.py | Sage | Plane characters without numerical specialization, graded repetition and the determinant twist |
| check_rectangle.py | Sage | Finite rectangle factors and integral coefficients, with omission and positivity controls |
| check_branches.py | Sage | Branch permutation via direct plane sum, including failures on dropping signs or contributions |

## Reading the results

Theorem 2.1 and §5 give the multiplication and its filtration. Theorem 10.1 identifies a complex. Theorems 11.1 and 11.3 distinguish two different splitting problems. Theorem 13.1 compares supported classes across bidegrees. The geometric proof of finite rectangle polynomiality is Proposition 8.2. For the generality of the algebra on a prescribed surface see Theorem 15.1. The rational logarithm has additional hypotheses in §16.
