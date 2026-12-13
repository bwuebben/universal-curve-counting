"""Run sage -python check_kernel.py. No character formulas are used."""
from itertools import combinations
from sage.all import QQ, PolynomialRing, matrix, prod, gcd

R = PolynomialRing(QQ, 't')
t = R.gen()
P = PolynomialRing(R, 'x')
x = P.gen()


def cluster(roots, branch, model):
    f = prod(x - u for u in roots)
    if model == 'node':
        # All marks lie on xy=t^3, with x/t distinct nonzero rationals.
        g = -((f-f[0])//x) * (t**3 // f[0])
        assert (x*g - t**3) % f == 0
    else:
        g = (branch*x) % f
        assert (g*(g**2-x**2)) % f == 0
    return f, g, roots


def generators(z, w):
    f, g, _ = z
    h, k, roots = w
    r = len(roots)
    return [x**i*gen for gen in (f, k-g) for i in range(r)]


def minors(z, w):
    h, k, roots = w
    r = len(roots)
    A = matrix(R, [[(a % h)[i] for i in range(r)] for a in generators(z, w)])
    return gcd(A.minors(r)).monic()


def alternants(z, w):
    _, _, roots = w
    r = len(roots)
    vandermonde = prod(roots[j]-roots[i] for i, j in combinations(range(r), 2))
    a = [matrix(R, [[g(u) for u in roots] for g in rows]).det()
         for rows in combinations(generators(z, w), r)]
    d = gcd(a).monic()
    assert d % vandermonde == 0
    return (d // vandermonde).monic(), d


def derivative(z, model):
    # Independent first variation of the remainder with varying cluster.
    f, g, _ = z
    n = f.degree()
    A = PolynomialRing(R, 'eps')
    eps = A.gen()
    B = PolynomialRing(A, 'X')
    X = B.gen()
    def lift(a):
        return B(a.list())
    def eq(u, v):
        return u*v-t**3 if model == 'node' else v*(v**2-u**2)
    cols = []
    for side in range(2):
        for i in range(n):
            ff = lift(f) + (side == 0)*eps*X**i
            gg = lift(g) + (side == 1)*eps*X**i
            rem = eq(X, gg) % ff
            cols.append([rem[j][1] for j in range(n)])
    # Conormal coefficients of the equation in (f,y-g)/(f,y-g)^2.
    a = eq(x, g) // f
    b = x if model == 'node' else 3*g**2-x**2
    # Vary f and g, using displacement (-df,+dg) on the two generators.
    conormal = [[(v*x**i % f)[j] for j in range(n)]
                for v in (-a, b) for i in range(n)]
    assert matrix(R, cols) == matrix(R, conormal)
    return matrix(R, cols).subs({t: 0}).rank()


def check():
    missed_normalization = missed_reduction = checks = 0
    for model in ['node', 'triple']:
        for n, r in [(1,1), (2,1), (2,2), (2,3)]:
            z = cluster([t*i for i in range(1, n+1)], 0, model)
            w = cluster([t*i for i in range(5, 5+r)], 1, model)
            fit = minors(z, w)
            assert fit == minors(w, z)
            for first, second in ((z, w), (w, z)):
                norm, raw = alternants(first, second)
                assert norm == fit and fit == t**fit.degree()
                missed_normalization += int(raw != fit)
                missed_reduction += int(t != fit)
                checks += 1
            print(model, (n,r), 'image', fit, 'central derivative ranks',
                  derivative(z, model), derivative(w, model))
    # Non-split generic roots over QQ(t). The ordinary intersection is two
    # copies of R/(t), with zeroth Fitting ideal (t^2).
    z, w = (x**2-t, P.zero(), [None]*2), (x**2, P.zero(), [None]*2)
    assert minors(z, w) == minors(w, z) == t**2
    print('PASS', checks, 'ordered determinant tests and', checks,
          'derivative matrices plus a double point with image (t^2).')
    print('Controls changed', missed_normalization, 'without norm,',
          missed_reduction, 'after reduction.')
    assert missed_normalization and missed_reduction


if __name__ == '__main__':
    check()
