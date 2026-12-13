# Circle exchange before taking the stable-pair index

Bernd Johannes Wuebben · December 13, 2026 · Preprint. [Article](main.pdf) · [LaTeX](main.tex) · [Abstract and citation](https://bwuebben.github.io/papers/circle-exchange-before-index/) · [Rights](../RIGHTS.md)

For a smooth projective complex curve of positive genus the two modified stable-pair indices already agree in [coherent K-theory over the Picard variety](https://arxiv.org/abs/2612.13019). This paper compares the supported direct images before taking classes. In curve degree one both arise by projection from one complex. The shift in the stated counting convention is $2(w-j+k)$. For genus and curve degree two at $(j,k)=(-2,1)$ there is an isomorphism over the Picard surface after that shift. The proof uses noncanonical splittings.

The determinant on the curve is retained long enough to detect two nonzero attachments that vanish on projection. No general correspondence in higher degree, assembly map of complexes or interpretation as normalizable states is claimed.

## Reproduction

Use Python 3, SageMath with `sage -python`, latexmk with pdfLaTeX, qpdf and Poppler. Run from this directory.

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py --render
```

The verifier rebuilds from the TeX files alone in a temporary directory, rejects reference and layout warnings, reconciles citations and PDF links, checks both PDFs and compares their text and each rendered page. Exact rendering depends on TeX, fonts and Poppler. Omit `--render` to skip pixel comparison. The supplied PDF and sources are never overwritten. `SOURCE.sha256` identifies the TeX sources for this edition.

The three calculations in [checks](checks) test the traces and local deformations, graded cohomology for the two degree-one projections, and both chart computations of the marked double. Files ending in `_results.txt` give their exact outputs. The centre calculation also includes supplementary combinatorial and character tests. There are no fitted inputs. The calculations are finite checks of the proofs. They do not establish the general theorems.
