"""Cube of restrictions for colliding lines. Run python3 check_components.py.

Compute on the subunions themselves in homogeneous degrees, over Q.
Every arrow is given by restriction of the conormal and ambient forms or
by wedging with the derivative of the whole subproduct at a vertex.
No box formula or replacement by the terms of a resolution enters the
calculation. The last two degrees are additional finite controls.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations


def monomials(total, k):
    if total < 0:
        return
    if k == 1:
        yield (total,)
        return
    for j in range(total + 1):
        for rest in monomials(total - j, k-1):
            yield (j,) + rest


def add(v, w, c):
    for i, b in w.items():
        v[i] = v.get(i, 0) + b*c
        if not v[i]:
            del v[i]


def rank(columns):
    rows = {}
    for col in columns:
        v = col.copy()
        while v:
            i = min(v)
            if i in rows:
                add(v, rows[i], -v[i])
            else:
                rows[i] = {j: Fraction(a, v[i]) for j, a in v.items()}
                break
    return len(rows)


def piece(n, vectors, degree, *, matrices=False):
    k = len(vectors)
    terms = {}
    for s in range(k, 0, -1):
        for subset in combinations(range(k), s):
            for r in range(3):
                for a in monomials(degree - (n-r)*s - r, k):
                    if all(a[i] for i in subset):
                        continue  # zero in the coordinate ring of this subunion
                    for form in combinations(range(2), r):
                        terms[subset, a, form] = k-s+r-2

    def arrows(subset, a, form):
        r, s = len(form), len(subset)
        for l, i in enumerate(subset):
            if s > 1:
                target = subset[:l] + subset[l+1:]
                b = tuple(m + (n-r)*(i == j) for j, m in enumerate(a))
                if not all(b[j] for j in target):
                    yield (target, b, form), (-1)**l
            if r == 2 or a[i]:
                continue
            b = tuple(m + int(j != i and j in subset) for j, m in enumerate(a))
            for h, v in enumerate(vectors[i]):
                if v and h not in form:
                    sign = (-1)**(k-s+sum(j < h for j in form))
                    yield (subset, b, tuple(sorted((h,)+form))), v*sign

    columns = defaultdict(list)
    diff = {}
    for key, p in terms.items():
        col = {}
        for out, c in arrows(*key):
            assert terms[out] == p+1
            add(col, {out: c}, 1)
        columns[p].append(col)
        diff[key] = col
    for col in diff.values():
        check = {}
        for j, c in col.items():
            add(check, diff[j], c)
        assert not check
    h = Counter(terms.values())
    for p, cols in columns.items():
        b = rank(cols)
        h[p] -= b
        h[p+1] -= b
    assert all(m >= 0 for m in h.values())
    if matrices:
        return +h, terms, diff
    return +h, len(terms)


def test(n, k, parallel=False):
    directions = [(1, 0), (0, 1)] + [(1, j) for j in range(1, k-1)]
    if parallel:
        directions[-1] = directions[0]
    h, total = Counter(), 0
    for degree in range(n*k+3):
        dims, count = piece(n, directions, degree)
        total += count
        h.update(dims)
        if not parallel and degree > n*k:
            assert not dims
    return h, total


if __name__ == '__main__':
    count = 0
    for k, limit in ((3, 8), (4, 4), (5, 2)):
        for n in range(2, limit+1):
            h, total = test(n, k)
            count += total
            p = k-3
            assert set(h) == {p, p+1}
            assert h[p]-h[p+1] == (n+1)**k-3*n**k+3*(n-1)**k-(n-2)**k
            if k == 3:
                assert h == {0: 3*n+2, 1: 3*n-4}
            print(f'k={k} n={n} degrees 0..{k*n+2}: h^{p}={h[p]}, h^{p+1}={h[p+1]}, Euler={(-1)**p*(h[p]-h[p+1])}')
    bad, _ = test(3, 3, parallel=True)
    assert bad == {0: 13, 1: 7} and bad[0]-bad[1] == 6
    print('Parallel relative directions, k=n=3:', sorted(bad.items()))
    print(f'PASS: {count} basis vectors for the ordinary crossings. Parallel control changes cohomology at fixed Euler characteristic.')
