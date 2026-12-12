# Spectral covers and poles of the stable-pair index on balanced local curves

Bernd Johannes Wuebben · 11 December 2026. [Read the paper](main.pdf) · [Paper page](https://bwuebben.github.io/papers/spectral-cover-poles/) · [Zenodo](https://doi.org/10.5281/zenodo.25108832).

Run `latexmk -pdf main.tex` to build the manuscript. The source uses the AMS article class.

The appendix tests two divisor incidences on an explicit plane quartic. From `ancillary/` run `sage -python choose_pair.py` for the rational curve and section dimensions, then `sage -python check_SA_SB.py 32003` for the ideal tests. The two pencils each have 12 ramification points and share none. Twelve distinct ordered common-fiber pairs, counted with multiplicity, remain before imposing double vanishing. The last condition excludes them all. [Recorded output](ancillary/quartic-32003.txt).
