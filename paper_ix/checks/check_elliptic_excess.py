"""Finite tests of edge polynomial and binomial relations. Python standard library, no stored curve counts."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, gcd, prod


@lru_cache(None)
def counts(n, t):
    if n == 1:
        return ((t,),)
    return tuple((i,) + rest for i in range(t+1) for rest in counts(n-1, t-i))


def minus(a, b):
    return tuple(x-y for x, y in zip(a, b))


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def monomial(n, i, a):
    return tuple(a * (j == i) for j in range(n))


def edge_polynomial(n, edges):
    # Enumerate all signed endpoint choices without multiplying polynomials.
    v = Counter()
    for choices in product((0, 1), repeat=len(edges)):
        ends = [edge[s] for edge, s in zip(edges, choices)]
        v[tuple(ends.count(i) for i in range(n))] += (-1)**sum(choices)
    return v


def rank_p(rows, prime):
    pivots = {}
    for row in rows:
        w = [c % prime for c in row]
        for i in range(len(w)):
            if not w[i]:
                continue
            if i not in pivots:
                inverse = pow(w[i], -1, prime)
                pivots[i] = [c*inverse % prime for c in w]
                break
            w = [(a-w[i]*b) % prime for a, b in zip(w, pivots[i])]
    return len(pivots)


def check_graph(n, edges, t):
    v = edge_polynomial(n, edges)
    cats = counts(n, len(edges)+t)
    extra = counts(n, t)
    mat = [[v[minus(a, b)] for a in cats] for b in extra]
    relations = []
    for (i, j), m in Counter(edges).items():
        outside = [tuple(a[h] for h in range(n) if h not in (i, j)) for a in cats]
        for group, r in product(sorted(set(outside)), range(m)):
            row = [comb(a[i], r) if key == group else 0 for a, key in zip(cats, outside)]
            if any(row):
                relations.append(row)
                assert all(sum(x*y for x, y in zip(row, z)) == 0 for z in mat)
    for prime in (2, 3, 5, 7):
        assert rank_p(mat, prime) == len(extra)
        assert rank_p(relations, prime) == len(cats)-len(extra)
    # Addition of free marks on each initial distribution, not just the sum on the diagonal.
    for alpha in counts(n, len(edges)):
        ways = [prod(comb(b, a) for a, b in zip(alpha, beta)) for beta in cats]
        for row in mat:
            assert sum(x*y for x, y in zip(ways, row)) == v[alpha]
    return len(relations)


trial = rcount = 0
for mult in product(range(3), repeat=3):
    edges = [e for e, m in zip(combinations(range(3), 2), mult) for _ in range(m)]
    for t in range(4):
        rcount += check_graph(3, edges, t)
        trial += 1
for t in range(3):
    rcount += check_graph(4, [(0, 1), (0, 1), (0, 2), (1, 3), (2, 3)], t)
    trial += 1
print("Graphs/lengths", trial, "nonzero binomial rows", rcount,
      "kernel and quotient ranks over F_2,F_3,F_5,F_7")
