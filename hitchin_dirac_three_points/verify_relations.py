"""Reproduce Proposition 12.2 and the plane comparison in §12.

uv run --no-project --with python-flint==0.9.0 --with sympy==1.14.0 python -B verify_relations.py

The curve calculation uses graded tensor products. The plane calculation
uses only the two charts. Both computations are self-contained.
The two computations meet at compare(), after both kernels have been found.
"""

from collections import defaultdict
from functools import cache
from itertools import combinations, permutations, product
from math import factorial
from flint import fmpq as Q, fmpq_mat, nmod_mat
from sympy import Matrix, symbols, expand, Rational, binomial, S

# A monomial on a base has one index per moving point (0 unit, 1..4
# mixed generators, 5 point), an exterior mask for Pic^2 and the power of h.
# Using the mixed coefficients as curve basis amounts to a signed permutation.


def summands(obj):
    return obj.items() if isinstance(obj, Poly) else [((), obj)]


@cache
def sign(a, b):
    return (-1) ** sum((a >> (i + 1)).bit_count() for i in range(4) if b >> i & 1)


@cache
def times(a, b):
    *curves, j, h = a
    *other, j2, h2 = b
    if j & j2:
        return 0, ()
    v = sign(j, j2)
    par = j.bit_count() % 2
    for i, (x, y) in enumerate(zip(curves, other)):
        if not y:
            continue
        if x == 5 or (y == 5 and x):
            return 0, ()
        if y != 5 and (par + sum(0 < z < 5 for z in curves[i + 1 :])) % 2:
            v = -v
        if x:
            if (x - 1) ^ 1 != y - 1:
                return 0, ()
            if x % 2 == 0:
                v = -v
            curves[i] = 5
        else:
            curves[i] = y
    return v, tuple(curves) + (j | j2, h + h2)


class Poly(dict):
    def __init__(self, r=()):
        super().__init__((i, a) for i, a in r if a)

    def __add__(self, b):
        out = defaultdict(int, self)
        for k, c in summands(b):
            out[k or self.identity] += c
        return Poly(out.items())

    __radd__ = __add__

    def __mul__(self, b):
        out = defaultdict(int)
        for i, x in self.items():
            for j, y in summands(b):
                v, k = times(i, j) if j else (1, i)
                if v:
                    out[k] += x * y * v
        return Poly(out.items())

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __pow__(self, n):
        return self * (self ** (n - 1)) if n else Poly([(self.identity, 1)])


def reduce_proj(p, N):
    if not N:
        return p
    out = defaultdict(int)
    for k, c in p.items():
        *b, j, h = k
        if h < N:
            out[k] += c
            continue
        # (h')^N=-theta (h')^(N-1)-theta^2/2 (h')^(N-2)
        if h == N:
            for m in [3, 12]:
                if not j & m:
                    out[tuple(b) + (j | m, N - 1)] -= c
            if not j:
                out[tuple(b) + (15, N - 2)] -= c
        if h == N + 1 and not j:
            out[tuple(b) + (15, N - 1)] += c
    return Poly(out.items())


def family(typ, l, m, n, a, b, slot, N=0):
    Poly.identity = (0,) * (a + b + 2)

    def basis(i, value):
        t = list(Poly.identity)
        t[i] = value
        return Poly([(tuple(t), 1)])

    zero = Poly()

    def group(I):
        return [sum((basis(i, j) for i in I), zero) for j in [5, 1, 2, 3, 4]]

    h, *u = group(range(a))
    k, *v = group(range(a, a + b))
    if typ == 12:
        k = -basis(-1, 1)
        v = [basis(-2, 1 << j) for j in range(4)]
    roots = [
        (zero, l, [zero] * 4),
        (h + 1, m, u),
        (h + k + (2 if typ == 111 else 1), n, [x + y for x, y in zip(u, v)]),
    ]
    zbar = sum(z for z, s, r in roots) * Q(1, 3)
    ubar = [sum(r[i] for z, s, r in roots) * Q(1, 3) for i in range(4)]
    roots = [
        (z - zbar, Q(s) - Q(1, 3), [r[i] - ubar[i] for i in range(4)])
        for z, s, r in roots
    ]
    A, B, c2, c3 = zero, zero, zero, zero
    p, r = [zero] * 4, [zero] * 4
    for z, s, w in roots:
        t = w[0] * w[1] + w[2] * w[3]
        A += z * s - t
        B += z * z * s - z * t * 2
        c2 += z * z
        c3 += z * z * z
        for i in range(4):
            p[i] += z * w[i]
            r[i] += z * z * w[i]
    x = roots[slot][0]
    return [A, B, c2, c3, x] + p + r, N


def tests():
    for f in sorted(set(permutations((1, 0, 0)))):
        u, v = int(f[0] > f[1]), int(f[1] > f[2])
        for l, m in product(range(1, 4), range(-2, 3)):
            n = 1 - l - m
            a = m - l + 2 + u
            b = n - m + 2 + v
            if n <= 0 and min(a, b) >= 0:
                yield (111, l, m, n, a, b, f.index(1))

    yield (12, 1, -1, 1, 1, 0, 0, 3)
    yield (12, 1, -1, 1, 0, 0, 2, 3)


def deg(M):
    return sum(d for i, d, k in M)


def ind(M):
    return sum(k for i, d, k in M)


def name(M):
    return "".join("ABbcxPQSTRUVW"[i] for i, d, k in M) or "1"


def monomials(n, w=(0, 0)):
    ds = [2, 4, 4, 6, 2] + [3] * 4 + [5] * 4
    ks = [2, 3, 2, 3, 1] + [2] * 4 + [3] * 4

    def rec(i, left, a, b):
        if not left:
            if a == 0 and b == 0:
                yield ()
            return
        if i == 13:
            return
        da, db = [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)][
            0 if i < 5 else 1 + (i - 5) % 4
        ]
        for t in range(min(left // ds[i], 2 if i == 4 else 1 if i >= 5 else n) + 1):
            for m in rec(i + 1, left - t * ds[i], a - t * da, b - t * db):
                yield ((i, ds[i], ks[i]),) * t + m

    return sorted(
        [m for d in range(n % 2, n + 1, 2) for m in rec(0, d, *w)],
        key=lambda m: (deg(m), ind(m), name(m)),
    )


def equations(f, M):
    gens, N = family(*f)

    @cache
    def value(m):
        if not m:
            return Poly([(Poly.identity, 1)])
        return gens[m[0][0]] * value(m[1:])

    rows = {}
    for i, m in enumerate(M):
        for key, val in reduce_proj(value(m), N).items():
            if key not in rows:
                rows[key] = [0] * len(M)
            rows[key][i] = val
    return list(rows.values())


# The last entries are the coefficients printed in the paper, multiplied
# by the coefficient of the omitted word in the integral version.
printed = {
    "cc": "24cc 5bbb",
    "Bcx": "24Bcx 5Abbx -4Abc -5Bbb -2bPU 2bQR -2bSW 2bTV 8cPQ 8cST 24xRU 24xVW",
    "bcP": "2bcP 1bbR",
    "cxR": "24cxR 5bbxP -3bbR",
    "xSTR": "12xSTR -2AbbP 3AbxR -12AcR -3BbR -3BbxP 6PRU -12PVW 18SRW -18TRV -6bPST 6xPQR 6xPSW -6xPTV",
}


def check_print(word, relation):
    terms = {}
    for item in printed[word].split():
        w = item.lstrip("-0123456789")
        terms[w] = Q(int(item[: -len(w)]))
    assert relation == {w: a / terms[word] for w, a in terms.items()}


def residue(v, p):
    v = Q(v)
    return int(v.p) * pow(int(v.q), -1, p) % p


def restrictions():
    families = list(tests())
    assert len(families) == 14 and len(set(families)) == 14
    coeffs = {}
    ranks = defaultdict(int)
    sizes = defaultdict(int)
    data = [
        (12, (0, 0), 1, 151, ["cc", "Bcx"], 332),
        (12, (1, 1), 4, 35, [], 997),
        (12, (2, 0), 4, 8, [], 7),
        (13, (1, 0), 4, 104, ["bcP", "cxR", "xSTR"], 419),
        (13, (2, 1), 8, 4, [], 784),
    ]
    # In each of the two sets of four odd letters, the absolute value
    # of each weight coordinate is at most one.
    for n in (12, 13):
        assert {
            w for w in product(range(3), repeat=2) if w[0] >= w[1] and monomials(n, w)
        } == {w for d, w, *_ in data if d == n}
    for n, weight, multiplicity, width, omitted, expected in data:
        M = monomials(n, weight)
        assert len(M) == width
        words = list(map(name, M))
        assert len(words) == len(set(words))
        rows = [row for f in families for row in equations(f, M)]
        kept = [i for i, w in enumerate(words) if w not in omitted]
        entries = [[row[i] for i in kept] for row in rows]
        p = 1009
        mod = nmod_mat([[residue(v, p) for v in row] for row in entries], p)
        determinant = int((mod.transpose() * mod).det())
        print(n, weight, len(M), len(kept), determinant)
        assert determinant == expected != 0
        ranks[n] += multiplicity * len(kept)
        sizes[n] += multiplicity * sum(deg(m) == n for m in M)
        if not omitted:
            continue
        D = fmpq_mat(entries)
        U = fmpq_mat([[row[words.index(w)] for w in omitted] for row in rows])
        dt = D.transpose()
        X = (dt * D).solve(dt * U)
        assert D * X == U
        for j, word in enumerate(omitted):
            assert deg(M[words.index(word)]) == n
            v = {word: Q(1)}
            for i, index in enumerate(kept):
                if deg(M[index]) == n and X[i, j]:
                    v[words[index]] = -X[i, j]
            assert len({ind(M[words.index(w)]) for w in v}) == 1
            print(word, v)
            check_print(word, v)
            coeffs[word] = v
    assert ranks == {12: 321, 13: 436} and sizes == {12: 171, 13: 228}
    return coeffs


# Plane. H=A1 and C=A0. First take the two sets of Jacobian minors
# separately, preserving the order within each exterior factor.

C, H, u, v = symbols("A0 A1 B1 B2")
coords = (H, C, u, v)
alpha = u**2 / (3 * v) - H * v
beta = -(u**3) / (3 * v) + 3 * H * u * v + 9 * C * v**2
gamma = 1 / (3 * v)
delta = -u / (3 * v)
M = Matrix([alpha, beta, gamma, delta]).jacobian(coords)
ws = [(1, 0), (2, -1), (-1, 2), (0, 1)]
dual = [(-1, -1), (-2, -1), (-1, -2)]  # weights include inverse determinant
duals = [{0: S.One, 2: 2 * H / 3}, {2: 1 / (3 * v)}, {1: S.One, 2: -u / (3 * v)}]


@cache
def minors(index):
    ans = {}
    for j in combinations(range(4), len(index)):
        ans[j] = expand(M.extract(index, j).det())
    return {k: m for k, m in ans.items() if m != 0}


def sources(d, k, m, n):
    if (m + n + d) % 2:
        return
    I = (m + n + d - 2 * k) // 2
    J = (m + n + d - 20) // 2
    for frame, (i0, j0) in enumerate(dual):
        for a, b in product(combinations(range(4), m), combinations(range(4), n)):
            i = i0 + sum(ws[t][0] for t in a + b)
            j = j0 + sum(ws[t][1] for t in a + b)
            for r in range(1, J - j + 1):
                for y in range((J - j - r) // 2 + 1):
                    x = I - i + y + 2 * r
                    z = J - j - r - 2 * y
                    if x >= 0:
                        yield frame, a, b, r, x, y, z


def boundary(src, shift=0):
    frame, a, b, r, x, y, z = src
    ans = defaultdict(int)
    coeff = alpha**x * gamma**y * delta**z * (-3 * v / u**3) ** r / (-3 * v)
    for (i, f), (j, g), (l, h) in product(
        minors(a).items(), minors(b).items(), duals[frame].items()
    ):
        for term in expand(coeff * f * g * h).as_ordered_terms():
            P = term.as_powers_dict()
            # The two remaining terms in the binomial have v-orders 2 and 3.
            maxord = (-1 - int(P[v])) // 2
            for s in range(maxord + 1 + shift):
                for t in range(s + 1):
                    vexp = P[v] + 2 * s + t
                    uexp = P[u] - 2 * s - t
                    if vexp >= 0 or uexp >= 0:
                        continue
                    key = (i, j, l, P[C] + t, P[H] + s - t, uexp, vexp)
                    ans[key] += (
                        term.as_coeff_Mul()[0]
                        * binomial(s, t)
                        * binomial(s + r - 1, s)
                        * 9 ** (s - t)
                        * 27**t
                    )
    return {a: c for a, c in ans.items() if c}


def plane():
    records = defaultdict(lambda: [0, 0])
    families = {}
    for d in [12, 13]:
        for k in range((d + 1) // 2, d + 1):
            for m, n in product(range(5), repeat=2):
                src = list(sources(d, k, m, n))
                if not src:
                    continue
                cols = [boundary(y) for y in src]
                assert cols == [boundary(y, 2) for y in src]
                rows = sorted({key for col in cols for key in col})
                rk = Matrix(
                    len(rows), len(src), lambda i, j: cols[j].get(rows[i], 0)
                ).rank()
                print(
                    "degree, index, exterior", d, k, m, n, "columns, rank", len(src), rk
                )
                records[d, k][0] += len(src)
                records[d, k][1] += rk
                families[d, k, m, n] = dict(zip(src, cols))
    assert records == {
        (12, 6): [8, 1],
        (12, 7): [1, 1],
        (13, 7): [16, 8],
        (13, 8): [4, 4],
    }
    return families


def act(word, coefficient):
    # Begin with dB1 dB2 in each slot. P,S and R,V contract.
    # Q,T and U,W multiply on the left. The second slot uses the
    # graded tensor sign from the current exterior degree in the first.
    letters = "PQSTRUVW"
    J = [2, 3, 6, 7]
    for t in reversed(word):
        if t not in letters:
            continue
        l = letters.index(t)
        target = l // 4 + (0 if l % 2 else 2) + (4 if l % 4 > 1 else 0)
        coefficient *= (-1) ** sum(i < target for i in J)
        if l % 2:
            assert target not in J
            J.append(target)
        else:
            J.remove(target)
            if l >= 4:
                coefficient /= 3
    e, f, g, h = (word.count(t) for t in "bcAB")
    coefficient *= (
        2**e * 3**f * (-1) ** (g + h) * factorial(g) * factorial(h) * Rational(1, 3**h)
    )
    assert word.count("x") <= 1
    i = tuple(j for j in sorted(J) if j < 4)
    j = tuple(j - 4 for j in sorted(J) if j >= 4)
    return (i, j, 2 - word.count("x"), f, e, -1 - g, -1 - h), coefficient


def compare(curve, charts):
    # Source key: dual frame, first wedge, second wedge, pole, three powers.
    both = (0, 1)
    checks = [
        ((12, 6, 2, 2), (1, both, both, 1, 0, 0, 0), [("cc", 3)]),
        ((12, 7, 2, 2), (2, both, both, 2, 0, 0, 0), [("Bcx", -6)]),
        ((13, 7, 1, 2), (1, (1,), both, 1, 0, 0, 0), [("bcP", Rational(9, 2))]),
        (
            (13, 7, 1, 2),
            (2, (0,), both, 1, 0, 0, 0),
            [("bcP", Rational(5, 2)), ("cxR", -6)],
        ),
        ((13, 8, 1, 2), (2, (1,), both, 2, 0, 0, 0), [("xSTR", 6)]),
    ]
    for block, src, combination in checks:
        image = defaultdict(int)
        for word, scalar in combination:
            for w, c in curve[word].items():
                key, value = act(w, scalar * Rational(str(c)))
                image[key] += value
        image = {a: c for a, c in image.items() if c}
        assert image == charts[block][src], (block, src, image, charts[block][src])
        print("Matched", block, src, combination)


if __name__ == "__main__":
    compare(restrictions(), plane())
