# Explicit pair (C, L) of genus three used in the cubic-support appendix.
#   C : plane quartic f = 0 through six integer points p_1..p_6
#   L = O_C(2H - D),  D = p_1 + ... + p_6,  so  deg L = 8 - 6 = 2
# Sections of L^k (twisted by K^j = O(jH)) are forms of degree 2k + j with
# order >= k at every p_i along C, modulo f.
# Run under Sage:  sage -python <script>.py
from sage.all import (QQ, GF, ZZ, PolynomialRing, PowerSeriesRing, matrix,
                      vector, Ideal)

PTS = [(0, 0), (1, 0), (0, 1), (2, 3), (-1, 2), (3, 5)]


def ring(K, names='X,Y,Z'):
    return PolynomialRing(K, names, order='degrevlex')


def monomials(R, d, nv=3):
    g = R.gens()[:nv]
    from itertools import combinations_with_replacement
    out = []
    for c in combinations_with_replacement(range(nv), d):
        m = R(1)
        for i in c:
            m *= g[i]
        out.append(m)
    return sorted(set(out), reverse=True)


def find_quartic(seed=1):
    """Return an integer quartic through PTS, smooth over Q, with small
    coefficients: a fixed quartic part of degree 4 in (X,Y) plus lower terms
    solved for."""
    R = ring(QQ)
    X, Y, Z = R.gens()
    mons = monomials(R, 4)
    import random
    random.seed(seed)
    while True:
        # random small top part, solve the remaining via linear algebra
        coeffs = {m: random.randint(-3, 3) for m in mons}
        free = [m for m in mons if m.degree(Z) >= 2]   # 6 monomials with Z^2
        fixed = [m for m in mons if m not in free]
        A = matrix(QQ, [[m(x, y, 1) for m in free] for (x, y) in PTS])
        b = vector(QQ, [-sum(coeffs[m] * m(x, y, 1) for m in fixed)
                        for (x, y) in PTS])
        if A.rank() < 6:
            continue
        sol = A.solve_right(b)
        f = sum(coeffs[m] * m for m in fixed) + sum(s * m for s, m in zip(sol, free))
        f = f * f.denominator()          # clear denominators: integer quartic
        f = R(f)
        sing = Ideal([f] + [f.derivative(v) for v in (X, Y, Z)])
        if sing.saturation(Ideal([X, Y, Z]))[0] != Ideal([R(1)]):
            continue
        return f


def local_param(f_aff, a, b, prec):
    """Power-series parametrization (x(t), y(t)) of f_aff(x,y)=0 at the smooth
    point (a,b)."""
    K = f_aff.base_ring()
    S = PowerSeriesRing(K, 't', default_prec=prec)
    t = S.gen()
    x, y = f_aff.parent().gens()
    fx, fy = f_aff.derivative(x), f_aff.derivative(y)
    if fy(a, b) != 0:
        X = a + t
        Yv = S(b)
        for _ in range(prec.bit_length() + 2):
            Yv = Yv - f_aff(X, Yv) / fy(X, Yv)
            Yv = Yv.add_bigoh(prec)
        return X.add_bigoh(prec), Yv
    assert fx(a, b) != 0
    Yv = b + t
    Xv = S(a)
    for _ in range(prec.bit_length() + 2):
        Xv = Xv - f_aff(Xv, Yv) / fx(Xv, Yv)
        Xv = Xv.add_bigoh(prec)
    return Xv, Yv.add_bigoh(prec)


class Pair:
    def __init__(self, K, f_int):
        self.K = K
        self.R = ring(K)
        X, Y, Z = self.R.gens()
        self.f = self.R(f_int)
        self.Ra = PolynomialRing(K, 'x,y')
        x, y = self.Ra.gens()
        self.faff = self.f(x, y, 1)
        self.prec = 12
        self.params = [local_param(self.faff, K(a), K(b), self.prec)
                       for (a, b) in PTS]

    def series(self, G, i):
        xt, yt = self.params[i]
        return G(xt, yt, 1)

    def order(self, G, i):
        s = self.series(G, i)
        return s.valuation()

    def sections(self, d, orders):
        """Basis (forms of degree d reduced mod f) of the space of forms with
        ord_{p_i} >= orders[i] along C."""
        mons = monomials(self.R, d)
        rows = []
        for i, k in enumerate(orders):
            ser = [self.series(m, i) for m in mons]
            for j in range(k):
                rows.append([s.padded_list(self.prec)[j] for s in ser])
        A = matrix(self.K, rows) if rows else matrix(self.K, 0, len(mons))
        ker = A.right_kernel().basis()
        forms = [sum(c * m for c, m in zip(v, mons)) for v in ker]
        red = [g.reduce([self.f]) for g in forms]
        red = [g for g in red if g != 0]
        if not red:
            return []
        mons2 = sorted(set(m for g in red for m in g.monomials()), reverse=True)
        M = matrix(self.K, [[g.monomial_coefficient(m) for m in mons2] for g in red])
        E = M.echelon_form()
        out = []
        for r in E.rows():
            if r != 0:
                out.append(sum(c * m for c, m in zip(r, mons2)))
        return out
