# Interchanging length and exterior degree on Hilbert schemes of plane curves

Bernd Johannes Wuebben · December 13, 2026 · Preprint. [Article](main.pdf) · [LaTeX](main.tex) · [Abstract and citation](https://bwuebben.github.io/papers/length-exterior-degree-plane-curves/) · [Rights](../RIGHTS.md)

Theorem 1.1 realizes both absolute exterior powers by projection from one incidence complex, in all lengths. Theorem 1.2 constructs a single commutative convolution algebra on pairs of cycle spaces through length and exterior degree $D+1$ for degree-$D$ plane curves. On positive bidegrees its derived indecomposables give the two relative objects after the stated shifts and canonical norms. The result allows nonreduced fibres. The support exception is $(1,1)$. The comparison on the whole linear system and the specialization statement have different meanings.

The public articles on [indecomposables](https://doi.org/10.5281/zenodo.25156831) and [subcurves](https://doi.org/10.5281/zenodo.25156877) supply the one-cycle theory and an example respectively. This interchange does not identify the two physical circle reductions.

## Reproduction

Use Python 3, SageMath with `sage -python`, latexmk with pdfLaTeX, qpdf and Poppler. Run from this directory.

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py --render
```

The verifier rebuilds from the TeX files alone in a temporary directory, rejects reference and layout warnings, reconciles citations and PDF links, checks both PDFs and compares their text and each rendered page. Exact rendering depends on TeX, fonts and Poppler. Omit `--render` to skip pixel comparison. The supplied PDF and sources are never overwritten. `SOURCE.sha256` identifies the TeX sources for this edition.

The verifier also compares each calculation with its text file in [checks](checks). The incidence test on a double and a triple uses nilpotents and distinguishes the norm and reduction conventions. The shift test exhausts the parity choices for differential, symmetry and associativity and includes a defective sign as a control. The calculations are finite checks of the proofs. They do not establish the general theorems.
