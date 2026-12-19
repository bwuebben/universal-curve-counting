"""Exact checks before taking Euler products. Python 3, standard library only.

The two tests compare individual local weights and individual characters.
No coefficient routines, matrix formulas or floating point arithmetic are used.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from quivers import tuples  # partition generation only


def clean(f):
    return {k: v for k, v in f.items() if v}


# Compare products of binomials 1-s^a p^b in the free group on their
# exponents. A negative D needs binomial reversal, including its monomial.
@lru_cache(None)
def B(k, D):
    f = Counter()
    for b in range(min(0, D), max(0, D)):
        for a, h, multiplicity in [(k+1, b, 1), (k, b+1, -1)]:
            if D < 0:
                multiplicity *= -1
            assert (a, h) != (0, 0)
            if h < 0 or (h == 0 and a < 0):
                f['sign'] += multiplicity
                f['s'] += a*multiplicity
                f['p'] += h*multiplicity
                a, h = -a, -h
            f[a, h] += multiplicity
    return clean(f)


def strip_case(alpha, gamma, e, g):
    A, G = len(alpha), len(gamma)
    assert G == A + g - e
    # Direct comparison Z_n / D(gamma), including the sign of each D.
    residual = Counter()
    for i, a in enumerate(alpha):
        for j, b in enumerate(gamma):
            residual.update(B(i-j-e, b-a))
    for i, a in enumerate(gamma):
        for j, b in enumerate(gamma):
            residual.subtract(B(i-j, b-a))

    # Divide by the Macdonald one-letter coefficient, (17)-(18) of BBC.
    a, b = alpha + (0,), gamma + (0, 0)
    for j in range(A):
        for i in range(j+1):
            residual.update(B(j-i, a[i]-a[j]))
            residual.update(B(j-i, b[i]-b[j+1]))
            first, second = ((a[i]-b[j], b[i]-a[j+1]) if e else
                             (b[i]-a[j], a[i]-b[j+1]))
            residual.subtract(B(j-i, first))
            residual.subtract(B(j-i, second))

    # F_0(alpha)/F_0(gamma) and the remaining framing factors telescope.
    for tau, mult in ((alpha, -1), (gamma, 1)):
        merge = residual.update if mult > 0 else residual.subtract
        for j, t in enumerate(tau):
            for i in range(j):
                merge(B(j-i, tau[i]-t))
            if not g:
                unframe = residual.subtract if mult > 0 else residual.update
                unframe(B(len(tau)-1-j, t))

    c_power = (sum((A+g-i-1)*v for i, v in enumerate(alpha))
               - sum((G-i-1+e)*v for i, v in enumerate(gamma)))
    residual['p'] -= c_power
    residual['s'] += c_power
    residual['sign'] %= 2
    assert not clean(residual), (alpha, gamma, e, g, clean(residual))


def strip_checks(cap=5, rows=5):
    count = 0
    for e, g in product(range(2), repeat=2):
        n = 0
        for A in range(rows+1):
            G = A+g-e
            if G < 0:
                continue
            for inc in combinations_with_replacement(range(cap+1), A+G):
                seq = inc[::-1]
                strip_case(seq[1-e::2], seq[e::2], e, g)
                n += 1
        print('strip weights', (e, g), n)
        count += n
    print('total exact strip comparisons', count, flush=True)


# Positions for the down steps of each diagram, with enough of the
# infinite empty tail retained for every cut used by the test.
def check_tuple(lam):
    r = len(lam)
    m = sum(map(sum, lam))
    bound = r*(m+3)
    down = {r*((row[j] if j < len(row) else 0)-j)+a
            for a, row in enumerate(lam) for j in range(m+7)}
    mu = tuple(u+j-r+1 for j, u in enumerate(sorted(down, reverse=True))
               if u+j >= r)
    assert sum(mu) == r*m
    steps = range(-bound, bound+1)
    ra = {t: sum(u >= t and (u-t) % r == 0 for u in down) for t in steps}
    R = {t: sum(u >= t for u in down) for t in steps}
    assert all(R[t]-R[t+1] == int(t in down) for t in steps[:-1])
    for cyclic in [False, True]:
        shapes = (mu,) if cyclic else lam
        spacing = 1 if cyclic else r
        origin = r-1 if cyclic else 0
        marks = [r-1] if cyclic else list(range(r))
        heights = R if cyclic else ra
        # The independent height labels below use powers of three.
        # Every single exponent and ordered nonzero difference is distinct.
        boxes, cuts = [], defaultdict(list)
        for a, row in enumerate(shapes):
            for j, width in enumerate(row):
                for i in range(width):
                    t = spacing*(i-j) + origin + a
                    power = 3**len(boxes)
                    boxes.append((t, j, power))
                    cuts[t].insert(0, power)
        if cyclic:
            assert all(sum(t % r == a for t, _, _ in boxes) == m for a in range(r))
        direct, folded = Counter(), Counter()
        const = {v: -int(t % r == r-1) if cyclic else -r for t, _, v in boxes}
        # Direct B + s B*, with inversion exchanging positive and negative.
        # A tag (t mod r, distance) specifies a positive chamber monomial.
        def letter(start, end, s, p, mult, head, tail):
            if cyclic and (end-start) % r:
                return
            if end > start:
                direct[0 if cyclic else start % r, end-start, s, p] += mult
            if end < start:
                direct[0 if cyclic else end % r, start-end, 1-s, -p] += mult
                if head:
                    const[head] -= mult
                if tail:
                    const[tail] += mult

        for t, j, v in boxes:
            for a in marks:
                letter(t, a, -j, -v, 1, None, v)
            for u, k, w in boxes:
                letter(t, u, k-j, w-v, -1, w, v)
                letter(t, u+spacing, k-j, w-v, 1, w, v)

        # Construct u,v from the actual slice parts in (6), without using
        # the difference/telescoping identity. Each item is (s,p,mult).
        def alpha(t, shift, sign, star):
            for idx, v in enumerate(cuts.get(t, ()), 1):
                power = shift+idx if star else shift-idx
                yield power, -v if star else v, sign
                yield power, 0, -sign

        us, vs = {}, {}
        for t in steps:
            e = int(t in down)
            u = [] if e else [(1, 0, 1)]
            v = [(-1, 0, 1)] if e else []
            u += list(alpha(t, e, 1, True))
            u += list(alpha(t-spacing, 1, -1, True))
            v += list(alpha(t-spacing, 0, 1, False))
            v += list(alpha(t, -e, -1, False))
            if u:
                us[t] = u
            if v:
                vs[t] = v

        for t, u in us.items():
            for w, v in vs.items():
                if w <= t or (cyclic and (w-t) % r):
                    continue
                for (i, j, m1), (k, l, m2) in product(u, v):
                    folded[0 if cyclic else t % r, w-t, i+k+heights[w]-heights[t], j+l] += m1*m2
        assert clean(direct) == clean(folded), (lam, cyclic, direct-folded, folded-direct)

        # Compare signed multiplicities after subtracting the single-path
        # negative-letter contribution. Each box is a separate unknown.
        for t, _, v in boxes:
            mark = r-1 if cyclic else t % r
            unprojected = (-int(t <= mark)
                           + len(cuts.get(t+spacing, ())) - len(cuts.get(t-spacing, ())))
            out = const[v]-unprojected-int(t in down)
            expected = ra[t+1]-ra[t] if cyclic else R[t+r]-R[t]
            assert out == expected, (lam, cyclic, t, v, out, expected)
    return (r+1)*m


def tuple_checks():
    count = boxes = 0
    for r, max_charge in [(1, 9), (2, 8), (3, 6), (4, 5), (5, 4), (6, 4), (7, 3)]:
        n = 0
        for m in range(max_charge+1):
            for lam in tuples(r, m):
                boxes += check_tuple(lam)
                n += 1
        count += n
        print('rank', r, 'charges 0 through', max_charge, 'tuples', n, flush=True)
    print('exact positive characters', 2*count, 'individual height exponents', boxes)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Checks require assertions enabled')
    strip_checks()
    tuple_checks()
