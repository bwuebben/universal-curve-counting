# What the proper subcurves of a plane curve do not determine

Bernd Johannes Wuebben · December 2026. [Article](main.pdf) · [LaTeX](main.tex) · [Rights](../RIGHTS.md)

## Reproduction

Use Python 3, SageMath (tested with 10.9), TeX Live with latexmk and pdfLaTeX, qpdf, and Poppler with pdfinfo, pdftotext and pdftoppm. From this directory run

    shasum -a 256 -c SHA256SUMS
    shasum -a 256 -c SOURCE.sha256
    python3 verify.py --render

The verifier copies only the listed article sources and scripts to an empty temporary directory. It compares each calculation byte for byte with the transcript supplied here. It then runs `latexmk -pdf -halt-on-error main.tex`, checks the log and the citation and bibliography sets, compares embedded URL targets with the source, checks both PDFs with qpdf, compares the extracted text and compares each page rendered at 120 dpi by the same renderer. A URL check verifies destinations in the document. It does not test a remote server. A different TeX Live or font version may change layout. The mathematical arguments do not rely on the finite tests.

To replay just one calculation, change directory to [checks](checks) and select a script from the table. For example,

    python3 -B check_components.py | diff -u components_results.txt -
    sage -python check_irreducible.py | diff -u irreducible_results.txt -

| Script | Runner | Scope |
|---|---|---|
| check_components.py | Python | Matrices on the actual subunions of lines, with a parallel-direction control |
| check_smoothing.py | Python | Jordan lengths from full cubical matrices through length eight, compared with a single-coordinate test |
| check_pencil.py | Python | Reconstruction of the pencil of relations and a changed slope |
| check_onset.py | Python | Simultaneous rank calculations over a finite splitting field through fourteen branches |
| check_irreducible.py | Sage | Local standard bases at the origin over cyclotomic fields, with perturbation one order later as control |
| check_defect.py | Sage | Tjurina lengths on thickenings of the parameter via three-variable local ideals |
| check_singular_quotient.py | Sage | Simultaneous kernels, annihilator ideals, socles and the two incorrect exponents surrounding the correct one |

## Checking the dependency

The mathematical input from [the companion](../paper_iii/README.md) is stated in §2. No external source file is needed to build this article or run its seven computations. To check cross-paper numbering, from this directory run

    python3 compare_companion.py ../paper_iii

The optional script builds the companion in isolation and checks the title and the labels in [the cross-reference table](checks/companion.tsv) against the cited numbers. This catches changes of title and numbering. The mathematical scope of the imports was checked by reading the proofs.

## What the comparison retains

Keep labels, inclusions, finite maps near the zero section and the restriction algebras. The simultaneous embedding into a fixed plane would already determine the union. The sharp lengths concern one exterior degree, one cohomology module, and the restriction diagram on each curve before diagonal pushforward. Endomorphisms mean module endomorphisms over the local ring of the symmetric power. The class calculation is integral in coherent theory. The vanishing in the moving examples is nonequivariant.

This is a constraint on reconstruction of local contributions. The proof supplies no map from an interaction module to an enumerative exponent. Equivalence on one edge of the grading diagram does not identify the physical circle reductions.
