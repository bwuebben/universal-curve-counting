# Integral Hilbert–Chow decomposition for multiple curves

Bernd Johannes Wuebben · December 2026. [Article](main.pdf) · [LaTeX](main.tex) · [Rights](../RIGHTS.md)

## Isolated reproduction

Requirements are Python 3.10 or newer with its standard library, a TeX Live distribution with latexmk and pdfLaTeX, qpdf and Poppler (pdfinfo, pdftotext, pdftoppm). With these programs on the path run

    shasum -a 256 -c SHA256SUMS
    python3 verify.py --render

The script copies only main.tex and check.py to an empty temporary directory, runs the tests, builds the file with the command below, checks the log, references and links, runs qpdf on both PDFs and compares text and the rendering of every page. Rendering is tested with the same installed renderer for both files. TeX releases and fonts can change pagination. A PDF file hash additionally depends on metadata.

    latexmk -pdf -halt-on-error main.tex
    python3 -B check.py | diff -u expected.txt -

## Scope of the tests

1. Over the field of two elements enumerate ideals of colength $n$ at the origin through length eight. Truncate at the $n$th maximal ideal power. Starting with the unit ideal, enumerate codimension-one subideals by the hyperplanes in the quotient of each ideal by its product with the maximal ideal. These reach every ideal by a composition series. Deduplicate by reduced bases. Compute block lengths independently from ranks of multiplication by powers of $x$. For each possible thickness compare counts with $2^{n-b}$ for the permitted partitions of $b$ parts. This checks punctual counts. It does not establish local triviality, specialization or any sheaf map.
2. Form tensor powers of the two-dimensional integral transvection directly, bypassing the change of variables in the paper. Apply the difference operator repeatedly, reducing the resulting matrices by integer row and column operations. Verify rank and every prime-power elementary divisor through the first zero for one through seven tensor factors. The examples include the first occurrences of orders two, three and four. These checks are independent of the inclusion matrix derivation and finite in scope.

[Expected output](expected.txt) is plain text. The [test program](check.py) incorporates the punctual enumeration from a direct enumeration and a separate direct integer matrix reduction. No hidden inputs, network services or local research packages are needed.
