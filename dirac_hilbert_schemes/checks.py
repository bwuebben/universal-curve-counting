"""Finite checks for the formulas in the paper. No analytic estimates are tested."""
from fractions import Fraction as F
from itertools import product, permutations
from math import prod


def partitions(n, cap=None):
    if not n:
        yield ()
        return
    for j in range(min(n, cap or n), 0, -1):
        for tail in partitions(n-j, j):
            yield (j,) + tail


def boxes(lam):
    for r, length in enumerate(lam):
        for c in range(length):
            yield length-c-1, sum(l > c for l in lam[r+1:])


def P(X, t, u):
    num = prod((1+b*X)*(1+X/b) for b in u)
    return X**(1-len(u))*num/((1-X*t)*(1-X/t))


def term(lam, q, t, u, a):
    return prod(q**(-a*(i-j))*t**(-a*(1+i+j))
                * P(q**(i+j+1)*t**(i-j), t, u) for i, j in boxes(lam))


def hook(lam, z, w, u):
    value = F(1)
    for i, j in boxes(lam):
        value *= prod((z**(2*i+1)-b*w**(2*j+1))
                      * (z**(2*i+1)-w**(2*j+1)/b) for b in u)
        value /= ((z**(2*i+2)-w**(2*j))*(z**(2*i)-w**(2*j+2)))
    return value


def pt(lam, q, t, g, a):
    # Monavari, Theorem 1.4 after transposing. The external degree sign is stripped.
    T, S = q/t, 1/(q*t)
    d = sum(lam)
    cols = [sum(l > j for l in lam) for j in range(lam[0])]
    n1, n2 = sum(j*j for j in cols), sum(j*j for j in lam)
    k = g-1+a
    assert n1 % 2 == n2 % 2 == d % 2
    value = q**(k*(n1-n2)//2)*t**(-k*(n1+n2)//2)
    den = prod((1-T**(i+1)*S**(-j))*(1-T**i*S**(-j-1)) for i,j in boxes(cols))
    return value*(T**n1/den)**(1-g)


def omega2(q, t, u):
    c = P(q, t, u)
    a2 = P(-q**2, -t**2, [v*v for v in u])
    return (sum(term(l, q, t, u, 0) for l in partitions(2))-(c*c+a2)/2)/c


def check_terms():
    counts = [0, 0, 0]
    for z, w in [(F(2), F(3)), (F(7, 2), F(5, 3))]:
        q, t = w/z, 1/(z*w)
        for m in range(1, 8):
            for lam, g in product(partitions(m), range(4)):
                u = list(map(F, (11, 13, 17)[:g]))
                for l in (1, 2, 3, 4):
                    U = [v**l for v in u]
                    val = term(lam, -(-q)**l, -(-t)**l, U, g-1)
                    assert val == hook(lam, (-z)**l, w**l, U)
                    counts[0] += 1
                for a in (-3, -1, 0, 1, 2):
                    assert pt(lam, q, t, g, a) == term(lam, q, t, [-t]*g, a)
                    counts[1] += 1
    for q, t in product(map(F, (2, 3, 5)), map(F, (7, 11, 13))):
        x, y = q*t, t/q
        lhs = 1/((1-x*x)*(1-y/x)) + 1/((1-y*y)*(1-x/y))
        assert lhs == (1/((1-x)*(1-y)) + 1/((1+x)*(1+y)))/2
        assert omega2(q, t, []) == 0
        for u in [(F(17), F(19)), (F(1), F(1)), (-t, -t)]:
            assert omega2(q, t, u) == ((t+1/t)*(q*q+1+q**-2)
                                       + sum(b+1/b for b in u))
            counts[2] += 1
    print('hook terms, transposed stable-pair terms, two-point examples:', counts)


def cycles(p):
    remaining = set(range(len(p)))
    while remaining:
        i = min(remaining)
        l = 0
        while i in remaining:
            remaining.remove(i)
            l += 1
            i = p[i]
        yield l


def test_exchange():
    # Evaluate diagonal matrix entries of a toy tensor representation by inversions.
    # Columns give the two exterior degrees and an independent ordinary weight.
    basis = [(0, 1, 2), (1, 1, 3), (2, 0, 5)]
    ntests = 0
    for size in range(1, 6):
        for p in permutations(range(size)):
            inversions = [(i,j) for i in range(size) for j in range(i+1, size) if p[i] > p[j]]
            fixed = [v for v in product(basis, repeat=size)
                     if all(v[i] == v[p[i]] for i in range(size))]
            for n, a in product((1, 2, 3), (-1, 0, 1, 2)):
                spin = n-1
                direct = 0
                for v in fixed:
                    parity = size*spin + sum(spin*spin + a*n*n + v[i][0]*v[j][0]
                                             + v[i][1]*v[j][1] for i,j in inversions)
                    direct += (-1 if parity % 2 else 1)*prod(x[2] for x in v)
                by_cycles = prod(sum((-1 if (spin+(l-1)*(k+h+a*n)) % 2 else 1)*b**l
                                     for k,h,b in basis) for l in cycles(p))
                assert direct == by_cycles
                ntests += 1
    print('permutation traces:', ntests)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled.')
    check_terms()
    test_exchange()
