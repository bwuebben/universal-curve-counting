"""Check the lift change of (5.1) with exact off-shell products.
The Jacobians and vector products are invariant under simultaneous
negation of h, x, p, Z and cancel from the comparison of lifts.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod


def chiral(root, left, right):
    return prod(root * i / j / (1 - root**2 * i**2 / j**2)
                for i in left for j in right)


def weights(roots, z, x, d):
    a, b, c, e = roots
    h = a*b
    assert h*c*e == 1
    # Ratios Z_i/Z_j do not depend on the common sign of Z.
    A, B, C = [chiral(r, z, z) for r in (a, b, c*e)]
    Z = [(1 if h > 0 else -1) * s**2 for s in z]
    U = prod(h / ((1-h*s)*(1-h/s)) for s in Z)
    ca, cb = [chiral(r, x, d) for r in (a, b)]
    cc, cd = [chiral(r, d, x) for r in (c, e)]
    return ((C/(A*B*U), A*B*U/C**2, A/B, prod(-s for s in Z)),
            (1/(ca*cb), ca*cb/(cc*cd), ca/cb, cc/cd))


def test():
    roots = [Q(2), Q(3), Q(5), Q(1, 30)]
    comparisons = 0
    for n in range(1, 6):
        z = list(map(Q, [7, 11, 13, 17, 19][:n]))
        x = list(map(Q, [23, 29, 31, 37][:n-1]))
        d = list(map(Q, [41, 43, 47, 53][:n-1]))
        x.append(Q(1)/prod(x))
        d.append(Q(1)/prod(d))
        base = weights(roots, z, x, d)
        for i, j in product(range(2), range(2, 4)):
            changed = [(-r if k in (i, j) else r) for k, r in enumerate(roots)]
            for before, after in zip(base, weights(changed, z, x, d)):
                H, h, a, b = (s/r for s, r in zip(after, before))
                assert (H, h, a, b) == ((-1)**n, 1, (-1)**n, (-1)**n)
                for g, u, v, w in product(range(4), *([range(-2, 3)]*3)):
                    assert H**(g-1)*h**u*a**v*b**w == (-1)**(n*(g-1+v+w))
                    comparisons += 1
    print(f"{comparisons} exact lift comparisons, both theories, ranks 1 to 5")
    cases = 0
    for n in range(1, 6):
        for flux in product(range(-2, 3), repeat=n):
            exponent = sum(m-r for i,m in enumerate(flux) for r in flux[i+1:])
            assert (exponent - (n-1)*sum(flux)) % 2 == 0
            cases += 1
    print(f"{cases} positive-root parity tests")


if __name__ == "__main__":
    test()
