"""Tests for degree one in one.tex. Run python3 check_circle_one.py.

Compare cohomology dimensions over Q, retaining the two summand labels
(i,h), the kappa weight and the cochain degree. Use the split pair model,
the stated normalizations and Serre duality as inputs. Work in local
frames for all lines. No claim about descent or the derived pair space.

The matrix for A = R Gamma(L) has rows (1,1),(2,2+s). Its kernel jumps
by one at s=0. Test s=1 and Q[s]/(s^r) for r=1,2,3, taking Q-dimensions.
Also test the zero 2x2 matrix, a fibre with h^0(L)=h^1(L)=2.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations
from math import comb


def rank(columns):
    """Sparse elimination over Q."""
    pivots = {}
    for column in columns:
        v = {i: Fraction(c) for i, c in column.items() if c}
        while v:
            lead = min(v)
            a = v[lead]
            if lead not in pivots:
                pivots[lead] = {i: c / a for i, c in v.items()}
                break
            for i, c in pivots[lead].items():
                v[i] = v.get(i, 0) - a * c
                if not v[i]:
                    del v[i]
    return len(pivots)


def cohomology(terms, order):
    """Expand all free terms over Q[s]/s^order, check d^2 and take ranks."""
    labels, differential = {}, {}
    for basis, sector, degree, arrows in terms:
        for power in range(order):
            key = basis, power
            assert key not in labels
            labels[key] = sector, degree
            col = Counter()
            for target, delta, c in arrows:
                if power + delta < order:
                    col[target, power + delta] += c
            differential[key] = col
    groups = defaultdict(list)
    for key, (sector, degree) in labels.items():
        groups[sector, degree].append(differential[key])
        square = Counter()
        for mid, c in differential[key].items():
            assert labels[mid] == (sector, degree + 1)
            for end, a in differential[mid].items():
                square[end] += c * a
        assert not any(square.values())
    dims = Counter(labels.values())
    for (sector, degree), columns in groups.items():
        image = rank(columns)
        dims[sector, degree] -= image
        dims[sector, degree + 1] -= image
    assert min(dims.values()) >= 0
    return +dims


def powers(n, size):
    """All exponent vectors for size variables of total degree n."""
    for indices in combinations_with_replacement(range(size), n):
        yield tuple(indices.count(j) for j in range(size))


def subsets(size, bound):
    for n in range(min(size, bound) + 1):
        yield from combinations(range(size), n)


def direct(charge, first, second):
    """Top Cech monomials x^(-1-a) theta_J times ordinary y^m eta_H.

    Each input gives dimensions in degrees 0,1 and the nonzero entries
    (row,column,s-power,coefficient) of the differential. Both theta and
    eta have degree -1. Each theta lowers the charge, each eta raises it.
    No reflection of exterior powers or residue formula is used here.
    """
    p, q, D = first
    u, v, E = second
    for J in subsets(q, q):
        remaining = charge - p + len(J)
        for free in range(remaining + 1):
            for a in powers(remaining - free, p):
                for H in subsets(v, free):
                    for m in powers(free - len(H), u):
                        arrows = []
                        for j, col, step, c in D:
                            if j in J and a[col]:
                                # Multiplication by x_col kills a simple pole.
                                b = list(a)
                                b[col] -= 1
                                K = tuple(t for t in J if t != j)
                                sign = (-1) ** (p + J.index(j))
                                arrows.append(((tuple(b), K, m, H), step, sign * c))
                        for j, col, step, c in E:
                            if j in H:
                                n = list(m)
                                n[col] += 1
                                K = tuple(t for t in H if t != j)
                                sign = (-1) ** (p + len(J) + H.index(j))
                                arrows.append(((a, J, tuple(n), K), step, sign * c))
                        yield (a, J, m, H), free, p - len(J) - len(H), arrows


def symmetric(n, letters, D):
    """Signed tensor coinvariants over Q. Letters carry (degree,sector).

    Apply the tensor differential before reducing each word to sorted
    order. The norm identifies these coinvariants with the invariants.
    """
    odd = {j for j, (degree, _) in enumerate(letters) if degree % 2}
    for word in combinations_with_replacement(range(len(letters)), n):
        if any(word.count(j) > 1 for j in odd):
            continue
        degree = sector = 0
        arrows = []
        for r, j in enumerate(word):
            for row, col, step, c in D:
                if col != j or (row in odd and row in word):
                    continue
                new = word[:r] + (row,) + word[r + 1 :]
                parity = degree + sum(
                    a > b for a, b in combinations(new, 2) if a in odd and b in odd
                )
                arrows.append((tuple(sorted(new)), step, (-1) ** parity * c))
            degree += letters[j][0]
            sector += letters[j][1]
        yield word, sector, degree, arrows


@lru_cache(None)
def reduce_monomial(exponents):
    """Coinvariant algebra of the ordered fibre over n coincident points.

    Modulo all elementary symmetric functions, h_j(x_j,...,x_n)=0
    (one-based indices), by inverting the total elementary polynomial.
    Reduce the leading x_j^j until the powers of x_j are less than j.
    """
    for j, power in enumerate(exponents, 1):
        if power >= j:
            result = Counter()
            for term in powers(j, len(exponents) + 1 - j):
                if term[0] == j:
                    continue
                new = list(exponents)
                new[j - 1] -= j
                for t, a in enumerate(term, j - 1):
                    new[t] += a
                result.subtract(reduce_monomial(tuple(new)))
            return result
    return Counter({exponents: 1})


def evaluation(n, h, alternate=True):
    """Rank of the evaluated h-fold wedges of 1,x,...,x^(n-1)."""
    columns = []
    for powerset in combinations(range(n), h):
        col = Counter()
        for exponents in permutations(powerset):
            inv = sum(a > b for a, b in combinations(exponents, 2))
            term = reduce_monomial(exponents + (0,) * (n - h))
            if alternate and inv % 2:
                col.subtract(term)
            else:
                col.update(term)
        columns.append(col)
    return rank(columns)


@lru_cache(None)
def original(k, D, order):
    """First translation tA, second (kappa/t) A^vee[-1]."""
    dual = [(j, i, s, -c) for i, j, s, c in D]
    raw = cohomology(direct(k, (2, 2, D), (2, 2, dual)), order)
    # Push the k-fold factor of the kernel, giving Sym^k(A + c A[-1]).
    letters = [(0, 0)] * 2 + [(1, 0)] * 2 + [(1, 1)] * 2 + [(2, 1)] * 2
    arrows = [(2 + i, j, s, c) for i, j, s, c in D]
    arrows += [(6 + i, 4 + j, s, -c) for i, j, s, c in D]
    pushed = cohomology(symmetric(k, letters, arrows), order)
    return raw, pushed


@lru_cache(None)
def rotated(e, g):
    """First translation qU, second (c/q)U for U=R Gamma(O)."""
    U = (1, g, ())
    raw = cohomology(direct(e - (g - 1), U, U), 1)
    # Push the e-fold factor of the kernel, giving Sym^e(U + kappa H[1]).
    letters = [(0, 0)] + [(1, 0)] * g + [(-1, 1)] * g + [(0, 1)]
    pushed = cohomology(symmetric(e, letters, ()), 1)
    return raw, pushed


def project(g, e, k, D, order, wedge, first):
    """Compare dimensions by (i,h,kappa exponent,cohomological degree)."""
    b, j = g - 1, e - (g - 1)
    raw, pushed = original(k, D, order) if first else rotated(e, g)
    n = e if first else k
    # On the rotated side the divisor line and translations are locally
    # free over the thickening. Tensoring by it multiplies Q-ranks by order.
    base = 1 if first else order
    pair, corrected, kernel = Counter(), Counter(), Counter()
    for p in range(n + 1):
        # Odd functions of the pair contribute p generators in degree -1.
        for (free, degree), m in raw.items():
            if first:
                i, h = e - p, free
                w, d = e - p - free, degree - p - j
                shift = 2 * (w - j)
            else:
                i, h = free, k - p
                w, d = -k + p + free, degree - p - k
                shift = -2 * k
            pair[i, h, w, d] += m * comb(n, p) * base
            corrected[i, h, w, d - shift] += m * comb(n, p) * base
        # Here p counts odd slots in the unintegrated factor of the kernel.
        for (sector, degree), m in pushed.items():
            i, h = (p, sector) if first else (sector, p)
            d = degree - b + (-p if first else p)
            kernel[i, h, i - h, d] += m * wedge[n, p] * base
    assert corrected == kernel, (first, g, e, k, corrected - kernel, kernel - corrected)
    return pair, kernel


def profile(dims, weight):
    return sorted((d, m) for (_, _, w, d), m in dims.items() if w == weight)


def run(limit):
    wedge = {(n, h): evaluation(n, h) for n in range(limit + 1) for h in range(n + 1)}
    assert all(r == comb(n, h) for (n, h), r in wedge.items())
    assert evaluation(2, 2, False) == 0
    print(
        f"Coincident marks n=0..{limit}. All {len(wedge)} exterior evaluations have full rank."
    )
    print(
        "Control at n=h=2. Replacing the determinant by the permanent gives rank 0, expected 1."
    )
    base = ((0, 0, 0, 1), (0, 1, 0, 1), (1, 0, 0, 2), (1, 1, 0, 2))
    generic = base + ((1, 1, 0, 1),)
    varying = base + ((1, 1, 1, 1),)
    models = [(generic, 1), (base, 1), (varying, 2), (varying, 3)]
    tests = pieces = 0
    for g in range(1, 5):
        for D, order in models + ([((), 1)] if g >= 3 else []):
            for e in range(limit + 1):
                for k in range(limit + 1):
                    for first in (True, False):
                        _, dims = project(g, e, k, D, order, wedge, first)
                        tests += 1
                        pieces += (e + 1) * (k + 1)
                        if first and k:
                            assert bool(dims) == (D != generic)
    print(
        f"g=1..4, e,k=0..{limit}. Generic, simple jump, thickenings of orders 2 and 3."
    )
    print("Double jump also tested for g=3,4. All differentials square to zero.")
    print(f"The shifted pair agrees with its projection in {tests} comparisons.")
    print(
        f"Checked {pieces} (i,h) summands including zeros, by weight and cochain degree."
    )

    print("Controls below give (cochain degree, Q-dimension).")
    orig, _ = project(1, 1, 0, base, 1, wedge, True)
    rot, _ = project(1, 1, 0, base, 1, wedge, False)
    # S_1=C. Tensor the original summands by cohomology in degrees 0,1
    # of O and K on an elliptic curve, both with dimensions (1,1).
    for w in (0, 1):
        left = [(d + j, m) for d, m in profile(orig, w) for j in (0, 1)]
        right = profile(rot, w)
        assert left == [(w - 2, 1), (w - 1, 1)]
        assert right == [(d - 2 * (w - 1), m) for d, m in left]
        assert sum((-1) ** (d % 2) * m for d, m in right) == 0
        print(
            f"g=1, (e,k)=(1,0), w={w}. Original {left}, rotated {right} over a point, Euler 0."
        )
    before, after = project(1, 0, 1, base, 1, wedge, False)
    assert profile(before, 0) == [(-2, 1)] and profile(after, 0) == [(0, 1)]
    print(
        "g=1, (e,k)=(0,1), w=0. Omitting the rotated shift leaves degree -2 instead of 0."
    )
    profiles = [
        profile(project(2, 0, 1, D, r, wedge, True)[0], 0)
        for D, r in [(generic, 1), (base, 1), (varying, 3), (base, 3)]
    ]
    assert profiles == [[], [(1, 1), (2, 1)], [(1, 1), (2, 1)], [(1, 3), (2, 3)]]
    print("g=2, (e,k)=(0,1), w=0. Original generic, jump, mod s^3, frozen mod s^3.")
    print(*profiles, "All four Euler characteristics vanish.")
    print(
        "Scope limited to dimensions of the local models and the exterior evaluation ranks."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    run(5)
