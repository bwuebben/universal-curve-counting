"""Solve the symmetric-power lift equations over Q. Run python3 check_threshold.py.

No algebra packages. Columns give the allowed images of the centered moments
in the kernel, and rows correspond to all averaged equations in the Jacobian
basis. The coefficient of the target is one in the mean relation.
"""
from fractions import Fraction
from math import comb


def pairs(maximum, minimum=0):
    return [(i, d-i) for d in range(minimum, maximum+1) for i in range(d+1)]


def terms(case, m):
    # Terms of f in displacement coordinates, with x,y at the centroid.
    for a, b in [(m, 1), (0, 3)] if case == "D" else [(m, 0), (0, 2)]:
        for i in range(a+1):
            for j in range(b+1):
                if i+j >= 2:
                    yield i, j, a-i, b-j, comb(a, i)*comb(b, j)


def basis(case, m):
    if case == "A":
        return [(i, 0) for i in range(m-1)]
    return [(i, 0) for i in range(2*m-1)] + [(i, 1) for i in range(m-1)]


def reduce_term(case, m, a, b):
    if case == "A":
        if b or a >= m-1:
            return None
        return (a, 0), 1
    # y^2 = -x^m/3, x^(m-1)y = x^(2m-1) = 0.
    a += (b//2)*m
    if a >= (m-1 if b % 2 else 2*m-1):
        return None
    return (a, b % 2), Fraction(-1, 3)**(b//2)


def independent(column, pivots):
    while column:
        key = min(column)
        value = column[key]
        if key not in pivots:
            pivots[key] = {j: Fraction(c, value) for j, c in column.items()}
            return True
        for j, c in pivots[key].items():
            column[j] = column.get(j, 0) - c*value
            if not column[j]:
                del column[j]
    return False


def ranks(case, m, n, mean_only=False):
    # For the moment of bidegree (i,j), allow all multiples of the Euler
    # syzygy. Centroid corrections only change a unit and are normalized
    # away in (D3). Higher moments
    # are products in the centered ring, hence map to zero.
    pivots = {}
    for i, j in pairs(n, 2):
        for a, b in basis(case, m):
            column = {}
            for u, v, x, y, coeff in terms(case, m):
                if u > i or v > j or (mean_only and (u, v) != (i, j)):
                    continue
                red = reduce_term(case, m, x+a, y+b)
                if red is not None:
                    monomial, scale = red
                    key = (i-u, j-v, *monomial)
                    column[key] = column.get(key, 0) + coeff*scale
            independent({j: c for j, c in column.items() if c}, pivots)
    before = len(pivots)
    independent({(0, 0, 0, 0): -1}, pivots)
    return before, len(pivots)


def main():
    tests = controls = 0
    for case in ("D", "A"):
        for m in range(2, 13):
            verdicts = []
            for n in range(2, 7):
                r, s = ranks(case, m, n)
                verdicts.append(f"{r}/{s}")
                predicted = 2 if case == "A" else (4 if m == 2 else 5)
                assert (r == s) == (n >= predicted), (case, m, n)
                tests += 1
                if case == "D" and 3 <= n < predicted:
                    a, b = ranks(case, m, n, True)
                    assert a == b and r != s
                    controls += 1
            print(f"{case} m={m:2d} coefficient/augmented ranks at lengths 2..6:", *verdicts)
    print(f"PASS {tests} comparisons. Dropping non-mean equations gave {controls} false splittings.")


if __name__ == "__main__":
    main()
