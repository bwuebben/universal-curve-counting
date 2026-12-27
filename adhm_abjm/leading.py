"""Exact check of the displacement coefficient from the unsimplified blocks.
Run with python3 -B leading.py. The polynomial variable is m. Each entry
of jI-H is expanded up to the largest proposed leading degree of the block.
No use of the interpolation conjugacy, Schur expansion or modular arithmetic.
"""
from itertools import combinations
from math import factorial


def add_series(out, d, sign, numerator):
    """Add sign * m**(numerator*d)/(1-m**d), numerator in {0,1}."""
    assert d
    if d < 0:
        d, sign, numerator = -d, -sign, 1 - numerator
    for i in range(d * numerator, len(out), d):
        out[i] += sign


def determinant(rows, bound):
    # After row i, record each minor on the first i rows by its column set.
    minors = {0: [1]}
    for row in rows:
        new = {}
        for mask, poly in minors.items():
            for col, entry in enumerate(row):
                if mask & (1 << col):
                    continue
                sign = (-1) ** ((mask >> (col + 1)).bit_count())
                target = new.setdefault(mask | (1 << col), [0] * (bound + 1))
                for i, x in enumerate(poly):
                    if x:
                        for k, y in entry:
                            if i + k > bound:
                                break
                            target[i + k] += sign * x * y
        minors = new
    return minors[(1 << len(rows)) - 1]


def test(A, B, s):
    K = [k for k in A if k >= s]
    T = sorted([b+1 for b in B] + [-a for a in range(s) if a not in A])
    r = len(K)
    E = [sum(K[:q]) + sum(T[:q]) for q in range(r+1)]
    bound = E[r]
    for j in range(r):
        rows = []
        for k in K:
            row = []
            for other in K:
                poly = [0] * (bound + 1)
                if other != k:
                    add_series(poly, k-other, 1, 0)
                else:
                    poly[0] = j
                    # (7.4) and (7.5), before cancelling any passed arm
                    for b in B:
                        add_series(poly, k+b+1, -1, 1)
                    for a in A:
                        if a != k:
                            add_series(poly, k-a, 1, 1)
                    for i in range(s):
                        add_series(poly, k-i, -1, 1)
                row.append([(i, v) for i, v in enumerate(poly) if v])
            rows.append(row)
        value = determinant(rows, bound)
        q = r-j
        first = E[q]
        derivative = (-1)**(q-1) * factorial(j) * factorial(q-1)
        assert not any(value[:first]), (A, B, s, j)
        assert value[first] == -q * derivative, (A, B, s, j, value[first])
    return r


if __name__ == "__main__":
    diagrams = levels = evaluations = 0
    for length in range(1, 7):
        for A in combinations(range(6), length):
            for B in combinations(range(6), length):
                diagrams += 1
                for s in range(max(A)+1):
                    levels += 1
                    evaluations += test(A, B, s)
    print(diagrams, "diagrams", levels, "levels", evaluations,
          "exact orders and signed leading coefficients")
