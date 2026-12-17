"""Checks on the split models of Sections 5, 7 and 8. Standard library."""
from fractions import Fraction as F


def models():
    # Units of area and both integrals are pi. Curvature varies on four
    # equal-area cells. This checks algebra and Gauss--Bonnet bookkeeping.
    cases = 0
    for b in range(1, 8):
        area = 4*b
        curv = (F(-3), F(-1, 2), F(1), F(-3, 2))
        assert sum(curv)*area/4 == -4*b
        for a in range(10):
            p = 2*a
            for m in map(F, (1, 2, 3, 5)):
                for i in range(5):
                    s = F(i*p, 4)
                    k = (s-p)/(2*area*m)
                    ell = area*(m*m-k*k)-s
                    if ell <= 0:
                        continue
                    # Direct square in the two columns, before substitution.
                    values = [(h/2-F(p, area)+(m-k)**2-2*k*k,
                               h/2+F(p, area)+(m+k)**2-2*k*k) for h in curv]
                    assert all(y-x == 2*s/area for x, y in values)
                    assert 2*b+sum(x for x, y in values)*area/4 == ell
                    assert all(x-h/2 == ell/area for h, (x, y) in zip(curv, values))
                    j = area*k*k
                    assert (p-s)**2 == 4*j*(ell+s+j)
                    assert (j == 0) == (s == p)
                    cases += 1
    print(cases, "exact variable-curvature split models")


def equal_potentials():
    for a, m2, k2, mk in [(2, F(4), F(1, 64), -F(1, 4)),
                          (0, F(255, 64), F(0), F(0))]:
        assert m2*k2 == mk*mk
        v = [-F(1, 2) + m2 - k2 + j*(F(a, 4)+2*mk) for j in (-1, 1)]
        assert v == [F(223, 64)] * 2
        ell, defect = 4+8*v[0], 8*k2
        assert ell == F(255, 8)
        assert 4*defect*(ell+defect) == (2*a)**2
    print("Equal scalar potentials and unequal connection costs in genus three")


def table():
    rows = []
    for g in range(2, 11):
        n, b = 4**g, g-1
        # Integrate on the ordered product, then apply orientation and weights.
        p1 = F(2, 3)*F(6*(-2*b), 8)*n*n
        for a in range(11):
            full = 2*(n*a)**2
            nu = F(full, 2*n*n)
            euler = (p1-full)/2
            f2 = euler/(4*n)
            assert nu == a*a == -F(b, 2)-4*f2/n
            assert (-1)**a * (-1)**(a+1) == -1
            if g == 3 and a <= 2:
                rows.append((b+a, b-a, (-1)**a, int(nu), 2*a, f2, 2*a))
    assert rows == [(2, 2, 1, 0, 0, -16, 0), (3, 1, -1, 1, 2, -32, 2),
                    (4, 0, 1, 4, 4, -80, 4)]
    print("99 double-family normalizations and the three genus-three rows")


if __name__ == "__main__":
    models()
    equal_potentials()
    table()
