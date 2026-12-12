"""Exact one-variable forms of the rank-level series.

x-first (the original index, "q-first"): for each n the coefficient of x^n of
    G_D(x,y) = [ A_{lam;c,s}(x, y p^{-D}; p) * A_{lam;c,s}(x, y; 1/p) ]_{p=1}
is computed as an exact rational function of y (and of c, or at a numerical c), from formula (A)
of circle_exchange_coefficients/disk.tex: each reverse plane partition contributes a finite
product of factors (1 - c w)/(1 - w), w = y^a c^b p^d, and the two infinite prefactors combine on
the projective line to the finite product
    prod_boxes prod_{i=-Dh-l}^{l} (1 - c Y p^i)/(1 - Y p^i),   Y = y^h c^l
(inverted, over i = l+1 .. -Dh-l-1, when Dh+2l+1 < 0).  The cotangent character is p = 1 + e and
the value at p = 1 is the constant term of a Laurent series in e; the polar part must vanish.

Then R_lam = 1/G_{-1} = G_1/G_0^2 in F[[x]], F = Q(c,y) or Q(y), and the contribution of lam to
sigma^{mb} I_m^{orig} on a curve of genus b+1 has rank
    (-1)^{mb} c^{b sum(l)} q^{-b H_lam} R_lam(q, t)^b,     y = t, c = 1/kappa.

y-first (the rotated index, "t-first") is obtained from the same code through the disk identity
A_{lam;c,s}(x,y) = A_{lam;s,c}(y,x): see rotated_exact() below, which uses formula (A) with the
roles exchanged (x <-> y, c <-> s = p/c) at each of the two fixed points of the projective line.
"""
from sage.all import QQ, ZZ, PolynomialRing, FractionField, LaurentSeriesRing
import cc_core as cc


class CtxY(object):
    def __init__(self, c=None, prec=12, var='y'):
        if c is None:
            P = PolynomialRing(QQ, ['c', var])
            self.F = FractionField(P)
            self.c, self.y = self.F.gens()
        else:
            P = PolynomialRing(QQ, var)
            self.F = FractionField(P)
            self.y = self.F.gen()
            self.c = self.F(QQ(c))
        self.prec = prec
        self.L = LaurentSeriesRing(self.F, 'e', default_prec=prec)
        self.e = self.L.gen()
        self._fac = {}
        self._pp = {}

    def ppow(self, n):
        if n not in self._pp:
            if n >= 0:
                self._pp[n] = self.L(1 + self.e) ** n
            else:
                self._pp[n] = (self.L(1 + self.e).add_bigoh(self.prec)) ** n
        return self._pp[n]

    def factor(self, ey, ec, ep):
        """(1 - c w)/(1 - w),  w = y^ey c^ec p^ep,  as a Laurent series in e = p - 1."""
        key = (ey, ec, ep)
        if key not in self._fac:
            w0 = self.y ** ey * self.c ** ec
            w = w0 * self.ppow(ep)
            num = 1 - self.c * w
            den = 1 - w
            assert num != 0 and den != 0, "invariant Euler factor %s" % (key,)
            self._fac[key] = (num.add_bigoh(self.prec)) / (den.add_bigoh(self.prec))
        return self._fac[key]


def S_term(lam, a, ctx, D, sign):
    """sum_{|d|=a} c^{-a} R_c(Delta H_d), exact in y; first fixed point: sign=+1 with y -> y p^{-D};
    second fixed point: sign=-1 (p -> 1/p)."""
    tot = ctx.L(0)
    for d in cc.rpps(lam, a):
        term = ctx.L(ctx.c ** (-a))
        for (ey, ec, ep), m in cc.delta_H(lam, d).items():
            epp = sign * ep - (D * ey if sign == 1 else 0)
            term = term * ctx.factor(ey, ec, epp) ** m
        tot = tot + term
    return tot


def pref_P1(lam, ctx, D):
    out = ctx.L(1)
    for (h, l) in cc.hook_leg(lam).values():
        cnt = D * h + 2 * l + 1
        if cnt >= 0:
            for i in range(-D * h - l, l + 1):
                out = out * ctx.factor(h, l, i)
        else:
            for i in range(l + 1, -D * h - l):
                out = out / ctx.factor(h, l, i)
    return out


def G_xfirst(lam, N, ctx, D):
    """[x^n] G_D for n <= N as elements of F (exact in y)."""
    S1 = [S_term(lam, a, ctx, D, 1) for a in range(N + 1)]
    S2 = [S_term(lam, a, ctx, D, -1) for a in range(N + 1)]
    pref = pref_P1(lam, ctx, D)
    out = []
    for n in range(N + 1):
        tot = ctx.L(0)
        for a in range(n + 1):
            tot = tot + S1[a] * S2[n - a]
        tot = tot * pref
        assert tot.prec() > 0, "insufficient precision at n=%d" % n
        assert tot.valuation() >= 0, "pole at p=1 at n=%d" % n
        out.append(ctx.F(tot[0]))
    return out


def ser_inv(f, N):
    out = [1 / f[0]]
    for n in range(1, N + 1):
        out.append(-sum(f[a] * out[n - a] for a in range(1, n + 1)) / f[0])
    return out


def ser_mul(f, g, N):
    return [sum(f[a] * g[n - a] for a in range(n + 1)) for n in range(N + 1)]


def ser_pow(f, e, N, one):
    out = [one] + [0 * one] * N
    if e < 0:
        f, e = ser_inv(f, N), -e
    for _ in range(e):
        out = ser_mul(out, f, N)
    return out


def R_xfirst(lam, N, ctx, check=False):
    """[x^n] R_lam, n <= N, exact in y.  R = 1/G_{-1}; with check also G_1/G_0^2."""
    Gm = G_xfirst(lam, N, ctx, -1)
    R = ser_inv(Gm, N)
    ok = None
    if check:
        G0 = G_xfirst(lam, N, ctx, 0)
        G1 = G_xfirst(lam, N, ctx, 1)
        R2 = ser_mul(G1, ser_inv(ser_mul(G0, G0, N), N), N)
        ok = all(R[n] == R2[n] for n in range(N + 1))
    return R, ok


def index_xfirst(m, b, ctx, N, Rs=None):
    """sigma^{mb} I_m^{orig} at the level of ranks, q-first: dict j -> coefficient of q^j in F,
    complete for j <= -D_m + N' where each lam is used through excess N."""
    out = {}
    lim = None
    for lam in cc.partitions_of(m):
        R = Rs[tuple(lam)] if Rs is not None else R_xfirst(lam, N, ctx)[0]
        Rb = ser_pow(R, b, N, ctx.F(1))
        H = cc.H_of(lam)
        sc = (-1) ** (m * b) * ctx.c ** (b * cc.legsum(lam))
        for n in range(N + 1):
            out[n - b * H] = out.get(n - b * H, ctx.F(0)) + sc * Rb[n]
        top = N - b * H
        lim = top if lim is None else min(lim, top)
    return {j: v for j, v in out.items() if j <= lim}, lim


# ----------------------------------------------------------------------------- y-first (rotated) form
# By the disk identity A_{lam;c,s}(x,y) = A_{lam;s,c}(y,x)
#   = prod_u F_s(x^{h_u} c^{-l_u}) * sum_e (y/s)^{|e|} R_s(H_x(E'_e) - H_x(E'_0)),
#   E'_e = sum x^{j-i} c^{-j} p^{-e_ij},  R_s(w) = (1 - s w)/(1 - w),  s = p/c.
# On the projective line the two prefactors combine to prod_u 1/((1 - x^h c^{-l})(1 - x^h c^{-l-1})),
# independently of D, and [y^k] G_D = sum_b T_b(x;p) p^{-D b} T_{k-b}(x;1/p) at p = 1.

def delta_H_rot(lam, e):
    """H_x(E'_e) - H_x(E'_0) as {(ex,ec,ep): mult}; monomial x^ex c^ec p^ep."""
    from collections import defaultdict
    out = defaultdict(int)
    bs = cc.boxes(lam)
    w = {b: (b[1] - b[0], -b[1], 0) for b in bs}
    for b in bs:
        for (ee, co) in cc.geom(e[b]):
            out[(w[b][0], w[b][1], w[b][2] + ee)] += co
    for u in bs:
        for v in bs:
            D = e[u] - e[v]
            ex = w[u][0] - w[v][0]
            ec = w[u][1] - w[v][1]
            ep = w[u][2] - w[v][2]
            for (ee, co) in cc.geom(D):
                out[(ex, ec, ep + ee)] += -co
                out[(ex + 1, ec, ep + ee)] += co
    return {k: m for k, m in out.items() if m != 0}


class CtxX(CtxY):
    """Same as CtxY with the exact variable named x (default) and the factor R_s."""

    def __init__(self, c=None, prec=12, var='x'):
        CtxY.__init__(self, c, prec, var)
        self._facs = {}

    def factor_s(self, ex, ec, ep, sign):
        """(1 - s w)/(1 - w), w = x^ex c^ec p^ep, s = p/c, then p -> p^sign."""
        key = (ex, ec, ep, sign)
        if key not in self._facs:
            w0 = self.y ** ex * self.c ** ec
            w = w0 * self.ppow(sign * ep)
            sw = self.y ** ex * self.c ** (ec - 1) * self.ppow(sign * (ep + 1))
            num = 1 - sw
            den = 1 - w
            assert num != 0 and den != 0, "invariant Euler factor %s" % (key,)
            self._facs[key] = (num.add_bigoh(self.prec)) / (den.add_bigoh(self.prec))
        return self._facs[key]


def T_term(lam, k, ctx, sign):
    """s^{-k} sum_{|e|=k} R_s(Delta H'_e), exact in x, with p -> p^sign."""
    tot = ctx.L(0)
    sinv_k = ctx.c ** k * ctx.ppow(-sign * k)
    for e in cc.rpps(lam, k):
        term = ctx.L(1)
        for (ex, ec, ep), m in delta_H_rot(lam, e).items():
            term = term * ctx.factor_s(ex, ec, ep, sign) ** m
        tot = tot + term
    return tot * sinv_k


def G_yfirst(lam, Ky, ctx, D):
    """[y^k] G_D for k <= Ky as elements of F (exact in x)."""
    T1 = [T_term(lam, k, ctx, 1) * ctx.ppow(-D * k) for k in range(Ky + 1)]
    T2 = [T_term(lam, k, ctx, -1) for k in range(Ky + 1)]
    pref = ctx.F(1)
    for (h, l) in cc.hook_leg(lam).values():
        pref = pref / ((1 - ctx.y ** h * ctx.c ** (-l)) * (1 - ctx.y ** h * ctx.c ** (-l - 1)))
    out = []
    for k in range(Ky + 1):
        tot = ctx.L(0)
        for b in range(k + 1):
            tot = tot + T1[b] * T2[k - b]
        assert tot.prec() > 0, "insufficient precision at k=%d" % k
        assert tot.valuation() >= 0, "pole at p=1 at k=%d" % k
        out.append(pref * ctx.F(tot[0]))
    return out


def R_yfirst(lam, Ky, ctx, check=False):
    Gm = G_yfirst(lam, Ky, ctx, -1)
    R = ser_inv(Gm, Ky)
    ok = None
    if check:
        G0 = G_yfirst(lam, Ky, ctx, 0)
        G1 = G_yfirst(lam, Ky, ctx, 1)
        R2 = ser_mul(G1, ser_inv(ser_mul(G0, G0, Ky), Ky), Ky)
        ok = all(R[n] == R2[n] for n in range(Ky + 1))
    return R, ok


def index_yfirst(m, b, ctx, Ky, Rs=None):
    """sigma^{mb} I_m^{rot} at the level of ranks, t-first: list over k <= Ky of rational functions of q (= ctx.y)."""
    out = [ctx.F(0)] * (Ky + 1)
    for lam in cc.partitions_of(m):
        R = Rs[tuple(lam)] if Rs is not None else R_yfirst(lam, Ky, ctx)[0]
        Rb = ser_pow(R, b, Ky, ctx.F(1))
        H = cc.H_of(lam)
        sc = (-1) ** (m * b) * ctx.c ** (b * cc.legsum(lam)) * ctx.y ** (-b * H)
        for k in range(Ky + 1):
            out[k] = out[k] + sc * Rb[k]
    return out
