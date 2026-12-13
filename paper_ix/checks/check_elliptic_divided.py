"""Compute the two relation lattices for ordered and equal inputs by Smith reduction.

Run with sage -python. No gap basis, h-generators or evaluation formulas
are used for the matrices. Inputs are the edge multiplicity and (n,k).
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import prod
from sage.all import ZZ, matrix


@lru_cache(None)
def orbits(n, k, low=0):
    if n == 1:
        return ((k,),) if k >= low else ()
    return tuple((a,)+rest for a in range(low, k//n+1)
                 for rest in orbits(n-1, k-a, a))


@lru_cache(None)
def vandermonde(n, m):
    v = {(0,)*n: 1}
    for i, j in combinations(range(n), 2):
        for _ in range(m):
            w = Counter()
            for a, value in v.items():
                for position, sign in ((i, 1), (j, -1)):
                    b = list(a)
                    b[position] += 1
                    w[tuple(b)] += sign*value
            v = {a: c for a, c in w.items() if c}
    return v


@lru_cache(None)
def kernel(n, k, m):
    basis = orbits(n, k)
    extra = k - m*n*(n-1)//2
    if extra < 0:
        return tuple({a: 1} for a in basis)
    poly = vandermonde(n, m)
    rows = []
    for b in orbits(n, extra):
        row = Counter()
        for a, coeff in poly.items():
            row[tuple(sorted(i+j for i, j in zip(a, b)))] += coeff
        rows.append([row[a] for a in basis])
    mat = matrix(ZZ, rows)
    return tuple({a: int(c) for a, c in zip(basis, row) if c}
                 for row in mat.right_kernel_matrix())


@lru_cache(None)
def splits(a, r, keep_first=False):
    # Count all actual subsets. Fix the least position in the first
    # block only when no ordering is imposed on the collection of blocks.
    out = Counter()
    for indices in combinations(range(len(a)), r):
        if keep_first and 0 not in indices:
            continue
        left = tuple(a[i] for i in indices)
        right = tuple(x for i, x in enumerate(a) if i not in indices)
        out[left, right] += 1
    return tuple((x, y, c) for (x, y), c in out.items())


def divided(f, r, basis):
    @lru_cache(None)
    def value(a):
        if len(a) == r:
            return f.get(a, 0)
        return sum(c * f[x] * value(y) for x, y, c in splits(a, r, True)
                   if x in f)
    return tuple(value(a) for a in basis)


def check(n, k, m, verbose=False):
    basis = orbits(n, k)
    rank = len(kernel(n, k, m))
    ordered = set()
    unordered = set()
    for r in range(2, n):
        for d in range(k+1):
            for f in kernel(r, d, m):
                # Collect all possible orbit functions on the complement.
                cols = {}
                for pos, a in enumerate(basis):
                    for x, y, c in splits(a, r):
                        if x in f:
                            cols.setdefault(y, [0]*len(basis))[pos] += c*f[x]
                ordered.update(map(tuple, cols.values()))
                # Other partial symmetries are products with a relation.
                # Dividing a sum gives the sum of divided powers plus
                # products, so integral basis elements suffice here.
                if n % r == 0 and d*(n//r) == k:
                    unordered.add(divided(f, r, basis))
    torsion = []
    for cols in (ordered, ordered | unordered):
        mat = matrix(ZZ, sorted(cols))
        div = [int(x) for x in mat.elementary_divisors() if x]
        assert len(div) == rank, (n, k, m, len(div), rank)
        # The ambient kernel is saturated, so nonunit elementary
        # divisors in the ambient lattice give the same torsion.
        torsion.append(tuple(x for x in div if x > 1))
    factors = ZZ(n).factor()
    expected = [(), ()]
    if k % n == 0 and len(factors) == 1:
        p, a = factors[0]
        expected[0] = (int(p),)
        if a == 1:
            expected[1] = (int(p),)
    assert torsion == expected, (n, k, m, torsion, expected)
    if verbose:
        print("m n k", m, n, k, "ambient", len(basis), "kernel", rank,
              "Smith torsion (ordered; symmetric)", *torsion)
    return tuple(map(prod, torsion))


totals = Counter()
for m in (2, 4, 6):
    for n in range(3, 10):
        for k in range(10):
            totals[check(n, k, m)] += 1
print("Small lattices m=2,4,6 n=3..9 k=0..9:", sum(totals.values()))
print("Counts by pair of torsion orders:", sorted(totals.items()))
for example in ((3, 6, 2), (3, 8, 2), (4, 12, 2), (4, 14, 2),
                (5, 20, 2), (6, 12, 2), (8, 16, 2), (9, 18, 2),
                (3, 12, 4), (3, 18, 6)):
    check(*example, verbose=True)
print("PASS. Smith divisors of the two transfer lattices, not a test of the geometric identifications.")
