# A crossing formula for the refined index of spectral cubics through length three

Bernd Johannes Wuebben · 11 December 2026. [Read the paper](main.pdf) · [Paper page](https://bwuebben.github.io/papers/spectral-cubic-crossing-formula/) · [Zenodo](https://doi.org/10.5281/zenodo.25110013).

Run `latexmk -pdf main.tex` to build the paper. The three geometric computations evaluate the root characters and genus-four terms in Sections 1–7. The two disk computations use the three partitions of the cover degree and compare the result over the rational function field in the volume character. From this directory run

```bash
uv run --with sympy python verify.py
uv run --with sympy python verify_length_two.py
sage -python verify_three.py
sage -python check_partition_index.py
sage -python check_disk.py
```

The two tabulated rational specializations used for comparison are in [reference-values.json](reference-values.json).
