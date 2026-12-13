# Integral relations in Hilbert schemes of nodal curves and compact stable-pair spaces

Bernd Johannes Wuebben · December 13, 2026 · Preprint. [Article](main.pdf) · [LaTeX](main.tex) · [Abstract and citation](https://bwuebben.github.io/papers/integral-relations-nodal-curves/) · [Rights](../RIGHTS.md)

An integral intersection calculation on a transverse slice gives a splitting obstruction on the unordered stratum. A second obstruction concerns products with a proper relation. At collision a prescribed finite family realizes the latter obstruction by integral transfers. The ambient threefold is compact. The calculation of the sheaf splitting is local on the reduced-divisor open.

## Reproduction

Use Python 3, SageMath with SymPy 1.14 available to `sage -python`, latexmk with pdfLaTeX, qpdf and Poppler. Run from this directory.

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py --render
```

The verifier rebuilds from the TeX files alone in a temporary directory, rejects reference and layout warnings, reconciles citations and PDF links, checks both PDFs and compares their text and each rendered page. Exact rendering depends on TeX, fonts and Poppler. Omit `--render` to skip pixel comparison. The supplied PDF and sources are never overwritten. `SOURCE.sha256` identifies the TeX sources for this edition.

The graph script tests 111 graph/length cases and 2,294 moment rows. The assembly check compares the elementary divisors for two transfer conventions in 210 small and ten larger lattices. The collision script tests 17 histograms and prime-power connecting maps. The calculations are finite checks of the proofs. They do not establish the general theorems.
