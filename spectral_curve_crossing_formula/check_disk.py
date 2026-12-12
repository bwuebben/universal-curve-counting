"""Compare the genus-four disk index with the length-three character (sage -python)."""

import sys
from pathlib import Path

from sage.all import QQ, LaurentSeriesRing, PowerSeriesRing, binomial

from verify_three import K, VOLUME, expected_character

sys.path.insert(0, str(Path(__file__).resolve().parent / "disk"))
import cc_core as partitions
import cc_exact as disk


class LocalContext(disk.CtxY):
    """Perform the disk calculation near p=1 over the Laurent series field in x."""

    def __init__(self, precision):
        self.prec = 5  # absolute precision for the p=1+e constant-term calculation
        self.F = LaurentSeriesRing(VOLUME, "x", default_prec=precision)
        self.x = self.F.gen().add_bigoh(precision)
        # The involution branch is t = -(1-x)^(-1/2).
        self.y = -sum(
            binomial(2*j, j) * self.x**j / QQ(4)**j for j in range(precision)
        )
        self.c = 1/K
        self.L = LaurentSeriesRing(self.F, "e", default_prec=self.prec)
        self.e = self.L.gen()
        self._fac, self._pp = {}, {}


def check(precision=15):
    ctx = LocalContext(precision)
    x, t = ctx.x, ctx.y
    series = PowerSeriesRing(ctx.F, "q", default_prec=4)
    q = series.gen().add_bigoh(4)
    total = series.zero()
    for shape in partitions.partitions_of(3):
        shift = 3 * (6 - partitions.H_of(shape))
        values, _ = disk.R_xfirst(shape, 3 - shift, ctx)
        scaled = [x * value for value in values]
        for value in scaled:
            assert value.valuation() >= 0 and value.prec() >= 3, (shape, value)
        row = sum(q**j * value for j, value in enumerate(scaled))
        total += q**shift * K**(-3 * partitions.legsum(shape)) * row**3

    reference = series((1 - K*t**-2)**3 * (1 - K*t**-3)**6)
    for j, multiplicity in enumerate((4, 6, 9)):
        reference *= ((1 - K*t**j*q) * (1 - t**(-j)*q))**multiplicity
    quotient = total * K**9 * (1 - t**-3)**6 * (1 - q) * (1 - K*q) / reference
    assert quotient[3].prec() >= 3
    assert [quotient[3][j] for j in range(3)] == expected_character()
    print("Disk and Hilbert calculations agree at x^0, x^1 and x^2 in length three over Q(kappa).")


if __name__ == "__main__":
    check()
