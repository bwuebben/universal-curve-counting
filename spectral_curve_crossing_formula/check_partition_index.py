"""Compare the cubic Hilbert calculation to the exact balanced rank formula.

Run with sage -python. The computation uses rational functions in the volume
character and keeps three coefficients at the involution.
"""
import sys
from pathlib import Path

from sage.all import QQ, PolynomialRing, PowerSeriesRing

COMMON = Path(__file__).resolve().parent / "disk"
sys.path.insert(0, str(COMMON))
import cc_core as partitions
import cc_exact as disk


def check():
    field = PolynomialRing(QQ, "kappa").fraction_field()
    k = field.gen()
    jets = PowerSeriesRing(field, "x", default_prec=3)
    x = jets.gen().add_bigoh(3)
    t = -1 - x / 2 - 3 * x**2 / 8
    qseries = PowerSeriesRing(jets, "q", default_prec=3)
    q = qseries.gen().add_bigoh(3)
    ctx = disk.CtxY(None, prec=7, var="t")

    def specialize(f):
        def polynomial(p):
            return sum((a * k**(-i) * t**j for (i, j), a in p.dict().items()), jets.zero())
        den = polynomial(f.denominator())
        assert den[0] != 0
        return polynomial(f.numerator()) / den

    total = qseries.zero()
    for shape in partitions.partitions_of(3):
        offset = 3 * (6 - partitions.H_of(shape))
        if offset > 2:
            continue
        values, ok = disk.R_xfirst(shape, 2 - offset, ctx, check=True)
        assert ok, shape
        # Remove each partition's possible simple pole before taking its genus power.
        reg = [specialize((1 - ctx.y**-2) * r) for r in values]
        series = sum(q**j * a for j, a in enumerate(reg))
        total += q**offset * k**(-3 * partitions.legsum(shape)) * series**3
    horizontal = (1 - k*t**-2)**3 * (1 - k*t**-3)**6
    hodge = qseries(horizontal)
    for j, multiplicity in enumerate((4, 6, 9)):
        hodge *= ((1 - k*t**j*q) * (1 - t**(-j)*q))**multiplicity
    ratio = total * k**9 * (1 - t**-3)**6 * (1-q) * (1-k*q) / hodge
    expected = [
        [1, 0, 0],
        [12*k/(1+k), 18*k*(k-1)/(1+k)**2,
         3*k*(59*k**2-14*k+35)/(4*(1+k)**3)],
        [12*k*(k**2+7*k+1)/(1+k)**2,
         54*k*(k-1)*(k**2+5*k+1)/(1+k)**3,
         3*k*(171*k**4+915*k**3-332*k**2+555*k+99)/(4*(1+k)**4)],
    ]
    for i in range(3):
        for j in range(3):
            assert ratio[i][j] == expected[i][j], (i, j)
    print("All nine coefficients agree with the balanced partition formula over Q(kappa).")


if __name__ == "__main__":
    check()
