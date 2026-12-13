# A one-mark criterion for specialization in local curve counting

Bernd Johannes Wuebben · December 13, 2026 · Preprint. [Article](main.pdf) · [LaTeX](main.tex) · [Abstract and citation](https://bwuebben.github.io/papers/one-mark-specialization/) · [Rights](../RIGHTS.md)

The trace form of one mark detects the individual boundary divisors of an integral nodal smoothing. Under a tensor hypothesis the rational pairing test gives integral excision and a simultaneous graded comparison on unipotent objects. The application to balanced series fixes the smooth inputs. This leaves the identification of general compact elementary contributions open.

## Reproduction

Use Python 3, SageMath with `sage -python`, latexmk with pdfLaTeX, qpdf and Poppler. Run from this directory.

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py --render
```

The verifier rebuilds from the TeX files alone in a temporary directory, rejects reference and layout warnings, reconciles citations and PDF links, checks both PDFs and compares their text and each rendered page. Exact rendering depends on TeX, fonts and Poppler. Omit `--render` to skip pixel comparison. The supplied PDF and sources are never overwritten. `SOURCE.sha256` identifies the TeX sources for this edition.

The surface check varies pinched handles over the integers and five fields and tests compatible changes of generators. The lattice check enumerates 7,317 arrays and computes tangent characters, torsion-twist dimensions, the moving parity correction and normalized triple factors. The series check changes integral coordinates both ways through curve degree seven and tests the elliptic fifth substitution. The calculations are finite checks of the proofs. They do not establish the general theorems.
