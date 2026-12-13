"""Test the interchange prediction directly by the plane partition sum.
Run sage -python check_branches.py. No fixed-ideal formula is used.
"""
from sage.all import QQ, LaurentSeriesRing, Partitions

def plane_coefficient(n, t, kappa):
    # There are at most 2n cotangent Euler factors with simple zeros.
    # Perturb in a direction which splits all nontrivial ratios at a=b up to sign.
    series = LaurentSeriesRing(QQ, 's', default_prec=4*n+8)
    s = series.gen().add_bigoh(4*n+8)
    a, b, e = t*(1+s), -t*(1+2*s), t**2
    total, singular_factors = series.zero(), 0
    for rows in Partitions(n):
        contribution = series.one()
        for j, width in enumerate(rows):
            for i in range(width):
                arm = width-i-1
                leg = sum(k > i for k in rows[j+1:])
                conormal = e/(a**i*b**j)
                assert (1-kappa*conormal)[0] != 0
                contribution *= (1-conormal)/(1-kappa*conormal)
                for w in (a**(arm+1)/b**leg, b**(leg+1)/a**arm):
                    assert (1-w).valuation() in (0, 1)
                    singular_factors += int((1-w).valuation() > 0)
                    contribution *= (1-kappa*w)/(1-w)
        total += contribution
    assert total.precision_absolute() > 0 and total.valuation() >= 0
    return total[0], singular_factors

def test(t, kappa, limit):
    p = t**2
    norm = [QQ.one()] + [QQ.zero()]*limit
    for i in range(1, limit//2+1):
        norm[2*i] = norm[2*i-2]*(1-kappa**2*p**i)/(1-p**i)
    ratio = [QQ.one()]
    singular_factors = 0
    for n in range(1, limit+1):
        v, count = plane_coefficient(n, t, kappa)
        singular_factors += count
        ratio.append(v - sum(ratio[i]*norm[n-i] for i in range(n)))
    assert singular_factors > 0
    linear = (1-kappa**2*p)/(1-kappa*p)
    assert ratio == [1, linear, kappa] + [0]*(limit-2)
    assert ratio[1] != -linear
    assert ratio[1] != (1-kappa**2*p)/(1+kappa*p)
    assert ratio[2] != -kappa
    print("t =", t, "kappa =", kappa, "quotient", ratio[:3],
          "zero through", limit, "singular Euler denominators", singular_factors)

if __name__ == "__main__":
    for t, kappa in [(QQ(2), QQ(3)/5), (QQ(-3)/2, QQ(2)/7),
                     (QQ(5)/3, QQ(-4)/7)]:
        test(t, kappa, 10)
    print("PASS 3 exchanged characters through length ten and all three omission or sign controls.")
