"""Finite checks only. Python 3.10+, standard library. No data files.

Enumerate ideals in F2[x,y]/(x,y)^n as subspaces without triangular rows.
Independently reduce tensor transvection powers using integer operations.
"""
from collections import Counter
from math import comb, factorial


def basis(rows):
    pivots = {}
    for v in rows:
        for i in sorted(pivots, reverse=True):
            if v >> i & 1:
                v ^= pivots[i]
        if v:
            i = v.bit_length() - 1
            pivots = {j: w ^ v if w >> i & 1 else w
                      for j, w in pivots.items()}
            pivots[i] = v
    return tuple(v for _, v in sorted(pivots.items()))


def partitions(n, bound):
    if n == 0:
        yield ()
    for i in range(1, min(n, bound) + 1):
        for rest in partitions(n - i, i):
            yield (i,) + rest


def binary_ideals(n):
    # All ideals of colength n fit in this local ring. Subideals of
    # codimension one are hyperplanes containing the radical times the ideal.
    mons = [(i, d - i) for d in range(n) for i in range(d + 1)]
    size = len(mons)
    std = tuple(1 << i for i in range(size))
    unit = dict(zip(mons, std))

    def shift(v, a, b):
        return sum(unit.get((i + a, j + b), 0)
                   for k, (i, j) in enumerate(mons) if v >> k & 1)

    ideals = {std}
    for _ in range(n):
        below = set()
        for ideal in ideals:
            rad = basis([shift(v, i, 1 - i) for v in ideal for i in (0, 1)])
            gens = []
            for v in ideal:
                if len(basis(rad + tuple(gens) + (v,))) > len(rad) + len(gens):
                    gens.append(v)
            for f in range(1, 1 << len(gens)):
                k = f.bit_length() - 1
                ker = [v ^ gens[k] if f >> j & 1 else v
                       for j, v in enumerate(gens) if j != k]
                below.add(basis(rad + tuple(ker)))
        ideals = below
    counts = Counter()
    for ideal in ideals:
        assert len(ideal) == size - n
        assert len(basis(ideal + tuple(shift(v, i, 1 - i)
                                      for v in ideal for i in (0, 1)))) == len(ideal)
        ranks = [len(basis(ideal + tuple(shift(v, j, 0) for v in std)))
                 - len(ideal) for j in range(n + 2)]
        shape = tuple(i for i in range(n, 0, -1)
                      for _ in range(ranks[i-1] - 2*ranks[i] + ranks[i+1]))
        counts[shape] += 1
    for m in range(1, n + 1):
        assert {a: v for a, v in counts.items() if a[0] <= m} == {
            a: 2**(n - len(a)) for a in partitions(n, m)}
    return len(counts), len(ideals)


def smith(rows):
    """Integral Euclidean row and column reduction to divisibility order."""
    m = [list(row) for row in rows]
    factors = []
    while m:
        pos = min(((abs(x), i, j) for i, row in enumerate(m)
                   for j, x in enumerate(row) if x), default=None)
        if pos is None:
            break
        _, i, j = pos
        m[0], m[i] = m[i], m[0]
        for row in m:
            row[j], row[0] = row[0], row[j]
        while True:
            # Replace the pivot by a smaller remainder whenever possible.
            for i in range(1, len(m)):
                if m[i][0]:
                    q, r = divmod(m[i][0], m[0][0])
                    if 2 * abs(r) > abs(m[0][0]):
                        q += 1
                    m[i] = [v-q*w for v, w in zip(m[i], m[0])]
                    if r:
                        m[0], m[i] = m[i], m[0]
                        break
            else:
                if any(m[0][1:]):
                    m = [list(row) for row in zip(*m)]
                    continue
                bad = next((i for i, row in enumerate(m)
                            if any(v % m[0][0] for v in row)), None)
                if bad is None:
                    break
                m[0] = [v+w for v, w in zip(m[0], m[bad])]
        factors.append(abs(m[0][0]))
        m = [row[1:] for row in m[1:]]
    assert all(b % a == 0 for a, b in zip(factors, factors[1:]))
    return factors


def prime_powers(numbers):
    parts = Counter()
    for x in numbers:
        assert x > 0
        p = 2
        while p * p <= x:
            q = 1
            while x % p == 0:
                x //= p
                q *= p
            if q > 1:
                parts[q] += 1
            p += 1
        if x > 1:
            parts[x] += 1
    return dict(sorted(parts.items()))


def predicted(s, h):
    for j in range(s-h+1):
        t = min(j, s-j-h)
        for i in range(t+1):
            yield from [factorial(h)*comb(t+h-i, h)] * (
                comb(s, i) - (comb(s, i-1) if i else 0))


def apply_difference(rows, s):
    # Apply the tensor product of s transvections to each column.
    a = [list(row) for row in rows]
    for bit in range(s):
        step = 1 << bit
        for i in range(1 << s):
            if i & step:
                a[i] = [u+v for u, v in zip(a[i], a[i-step])]
    return [[u-v for u, v in zip(r, t)] for r, t in zip(a, rows)]


def check():
    for n in range(1, 9):
        types, ideals = binary_ideals(n)
        print(f"length {n}: {ideals} binary ideals in {types} partitions")
    for s in range(1, 8):
        rows = [[int(i == j) for j in range(1 << s)] for i in range(1 << s)]
        for h in range(1, s+2):
            rows = apply_difference(rows, s)
            actual = smith(rows)
            entries = list(predicted(s, h))
            assert len(actual) == len(entries)
            assert prime_powers(actual) == prime_powers(entries)
            if h == 1:
                print(f"s={s}, rank={len(actual)}, elementary divisors={prime_powers(actual)}")
            if h == s:
                assert actual == [factorial(s)]
            if h == s+1:
                assert not actual
    print("All powers through the first zero agree by exact integral reduction.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    check()
