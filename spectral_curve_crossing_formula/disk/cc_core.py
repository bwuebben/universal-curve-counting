"""Rank-level computation of the two stable-pair indices from the disk series.

Run with `sage -python` from the project root.

Conventions (copied from circle_exchange_coefficients/disk.tex, eq. (A), and
circle_exchange_coefficients/family.tex, eq. (family-scalar)):

  boxes (i,j), i to the right, j downwards, (0,0) northwest;  leg = boxes below in the column;
  reverse plane partition d: weakly increasing to the right and down;
  E_d = sum y^{j-i} s^{-j} p^{-d_ij},  s = p/c,  c = 1/kappa;
  H_y(E) = (E - (1-y) E E^*)/(1-p);
  A_{lam;c,s}(x,y) = prod_u F_c(y^{h_u} s^{-l_u}) * sum_d (x/c)^{|d|} R_c(H_y(E_d)-H_y(E_0)),
  R_c(w) = (1-cw)/(1-w), negative powers of y reflected before expansion at y=0;
  disk degree (n,k) <-> q^{-b H_lam + n} t^k, removed scalar (-1)^{mb} q^{-b H_lam} c^{b sum(l+1/2)}.

Method:
on the projective line with L = O(D) the series of Euler characteristics is
    G_D(x,y) = sum [x^a y^b]A(p) p^{-D b} [x^{n-a} y^{k-b}]A(1/p)  at p = 1,
and G_D = U W^D.  On a curve of genus g = b+1 with deg L = b the rank of the contribution of
lam, after removal of the scalar, is U^{-b} W^{b} = R_lam^b with R_lam = G_1/G_0^2 (= 1/G_{-1}).

Here the cotangent character is written p = 1 + e and every quantity is a truncated Laurent
series in e, so that the value at p = 1 is the constant term; the vanishing of the polar part
is checked.  The base field is Q (numerical c) or Q(c).
"""
from sage.all import QQ, ZZ, PolynomialRing, FractionField, LaurentSeriesRing
from collections import defaultdict


# ----------------------------------------------------------------------------- combinatorics
def boxes(lam):
    return [(i, j) for j, r in enumerate(lam) for i in range(r)]


def hook_leg(lam):
    lamT = [sum(1 for r in lam if r > i) for i in range(lam[0])] if lam else []
    out = {}
    for (i, j) in boxes(lam):
        arm = lam[j] - i - 1
        leg = lamT[i] - j - 1
        out[(i, j)] = (arm + leg + 1, leg)
    return out


def H_of(lam):
    return sum(h for (h, l) in hook_leg(lam).values())


def legsum(lam):
    return sum(l for (h, l) in hook_leg(lam).values())


def partitions_of(m):
    def rec(m, mx):
        if m == 0:
            yield []
            return
        for a in range(min(m, mx), 0, -1):
            for rest in rec(m - a, a):
                yield [a] + rest
    return list(rec(m, m))


def rpps(lam, size):
    bs = sorted(boxes(lam), key=lambda b: (b[0] + b[1], b[0]))
    res = []

    def rec(k, d, rem):
        if k == len(bs):
            if rem == 0:
                res.append(dict(d))
            return
        (i, j) = bs[k]
        lo = 0
        if (i - 1, j) in d:
            lo = max(lo, d[(i - 1, j)])
        if (i, j - 1) in d:
            lo = max(lo, d[(i, j - 1)])
        for v in range(lo, rem + 1):
            d[(i, j)] = v
            rec(k + 1, d, rem - v)
            del d[(i, j)]

    rec(0, {}, size)
    return res


def geom(D):
    if D > 0:
        return [(-e, 1) for e in range(1, D + 1)]
    if D < 0:
        return [(e, -1) for e in range(0, -D)]
    return []


def delta_H(lam, d):
    """H_y(E_d) - H_y(E_0) as {(ey,ec,ep): mult}; monomial y^ey c^ec p^ep."""
    out = defaultdict(int)
    bs = boxes(lam)
    w = {b: (b[1] - b[0], b[1], -b[1]) for b in bs}
    for b in bs:
        for (e, co) in geom(d[b]):
            out[(w[b][0], w[b][1], w[b][2] + e)] += co
    for u in bs:
        for v in bs:
            D = d[u] - d[v]
            ey = w[u][0] - w[v][0]
            ec = w[u][1] - w[v][1]
            ep = w[u][2] - w[v][2]
            for (e, co) in geom(D):
                out[(ey, ec, ep + e)] += -co
                out[(ey + 1, ec, ep + e)] += co
    return {k: m for k, m in out.items() if m != 0}


# ----------------------------------------------------------------------------- context
class Ctx(object):
    """Base field, the value of c, and the ring of Laurent series in e = p - 1."""

    def __init__(self, c=None, prec=40):
        if c is None:
            self.K = FractionField(PolynomialRing(QQ, 'c'))
            self.c = self.K.gen()
        else:
            self.K = QQ
            self.c = QQ(c)
        self.prec = prec
        self.L = LaurentSeriesRing(self.K, 'e', default_prec=prec)
        self.e = self.L.gen()
        self._pp = {}

    def ppow(self, n, sign):
        """(p^sign)^n as a series in e, p = 1 + e."""
        key = n * sign
        if key not in self._pp:
            if key >= 0:
                v = self.L(1 + self.e) ** key
            else:
                v = (self.L(1 + self.e).add_bigoh(self.prec)) ** key
            self._pp[key] = v
        return self._pp[key]

    def mono(self, ec, ep, sign):
        """c^ec p^ep with p replaced by p^sign."""
        return self.c ** ec * self.ppow(ep, sign)


def _mul_1m(ser, a, e, K1):
    """ser *= (1 - a y^e), in place, truncated at y^K1."""
    for i in range(K1 - 1, e - 1, -1):
        ser[i] = ser[i] - a * ser[i - e]


def _div_1m(ser, a, e, K1):
    """ser /= (1 - a y^e), in place."""
    for i in range(e, K1):
        ser[i] = ser[i] + a * ser[i - e]


def vertex(lam, N, Ky, ctx, sign=1):
    """{(a,b): [x^a y^b] A_{lam;c,s}(x,y)} for a<=N, b<=Ky, with cotangent character p^sign,
    as Laurent series in e."""
    L, c = ctx.L, ctx.c
    K1 = Ky + 1
    hl = hook_leg(lam)
    # prefactor prod_u F_c(y^h s^{-l}),  s^{-l} = c^l p^{-l}
    pref = [L(0)] * K1
    pref[0] = L(1)
    for (h, l) in hl.values():
        F = [L(0)] * K1
        coef = L(1)
        j = 0
        z = ctx.mono(l, -l, sign)
        zj = L(1)
        while h * j < K1:
            F[h * j] = coef * zj
            # next: (c;p)_{j+1}/(p;p)_{j+1}
            coef = coef * (1 - c * ctx.ppow(j, sign)) / (1 - ctx.ppow(j + 1, sign))
            zj = zj * z
            j += 1
        new = [L(0)] * K1
        for i in range(K1):
            if pref[i] == 0:
                continue
            for jj in range(0, K1 - i):
                if F[jj] != 0:
                    new[i + jj] = new[i + jj] + pref[i] * F[jj]
        pref = new
    out = {}
    for a in range(N + 1):
        tot = [L(0)] * K1
        for d in rpps(lam, a):
            ser = [L(0)] * K1
            scal = L(c) ** (-a)
            ops = []
            for (ey, ec, ep), m in delta_H(lam, d).items():
                mu = ctx.mono(ec, ep, sign)
                if ey == 0:
                    num, den = 1 - c * mu, 1 - mu
                    assert num != 0 and den != 0, "invariant Euler factor"
                    scal = scal * (num / den) ** m
                elif ey > 0:
                    if ey < K1:
                        ops.append((ey, c * mu, mu, m))
                else:
                    # (1-cw)/(1-w) = c (1 - c^{-1}w^{-1})/(1 - w^{-1})
                    scal = scal * L(c) ** m
                    if -ey < K1:
                        ops.append((-ey, 1 / (c * mu), 1 / mu, m))
            ser[0] = scal
            for (e, anum, aden, m) in ops:
                if m > 0:
                    for _ in range(m):
                        _mul_1m(ser, anum, e, K1)
                        _div_1m(ser, aden, e, K1)
                else:
                    for _ in range(-m):
                        _mul_1m(ser, aden, e, K1)
                        _div_1m(ser, anum, e, K1)
            for i in range(K1):
                tot[i] = tot[i] + ser[i]
        for b in range(K1):
            acc = L(0)
            for i in range(b + 1):
                acc = acc + tot[i] * pref[b - i]
            out[(a, b)] = acc
    return out


def glue(Vp, Vm, N, Ky, D, ctx):
    """G_D[n][k] = constant term of sum_{a,b} Vp[a,b] p^{-D b} Vm[n-a,k-b]."""
    G = {}
    for n in range(N + 1):
        for k in range(Ky + 1):
            tot = ctx.L(0)
            for a in range(n + 1):
                for b in range(k + 1):
                    tot = tot + Vp[(a, b)] * ctx.ppow(-D * b, 1) * Vm[(n - a, k - b)]
            assert tot.prec() > 0, "insufficient precision at %s: %s" % ((n, k), tot.prec())
            assert tot.valuation() >= 0, "pole at p=1 at %s: %s" % ((n, k), tot)
            G[(n, k)] = ctx.K(tot[0])
    return G


# ----------------------------------------------------------------------------- 2D series
def smul(F, H, N, Ky):
    out = {}
    for n in range(N + 1):
        for k in range(Ky + 1):
            out[(n, k)] = sum(F[(a, b)] * H[(n - a, k - b)] for a in range(n + 1) for b in range(k + 1))
    return out


def sinv(F, N, Ky):
    out = {}
    f0 = F[(0, 0)]
    for n in range(N + 1):
        for k in range(Ky + 1):
            if (n, k) == (0, 0):
                out[(0, 0)] = 1 / f0
            else:
                s = sum(F[(a, b)] * out[(n - a, k - b)] for a in range(n + 1) for b in range(k + 1) if (a, b) != (0, 0))
                out[(n, k)] = -s / f0
    return out


def spow(F, e, N, Ky, one=1):
    out = {(n, k): (one if (n, k) == (0, 0) else 0 * one) for n in range(N + 1) for k in range(Ky + 1)}
    if e < 0:
        F, e = sinv(F, N, Ky), -e
    for _ in range(e):
        out = smul(out, F, N, Ky)
    return out


def R_series(lam, N, Ky, ctx, check=True):
    """R_lam = G_1/G_0^2 as {(n,k): coefficient}; also checks G_1 G_{-1} = G_0^2 (locality)."""
    Vp = vertex(lam, N, Ky, ctx, 1)
    Vm = vertex(lam, N, Ky, ctx, -1)
    G0 = glue(Vp, Vm, N, Ky, 0, ctx)
    G1 = glue(Vp, Vm, N, Ky, 1, ctx)
    R = smul(G1, sinv(smul(G0, G0, N, Ky), N, Ky), N, Ky)
    ok = None
    if check:
        Gm = glue(Vp, Vm, N, Ky, -1, ctx)
        prod_ = smul(R, Gm, N, Ky)
        ok = all(prod_[(n, k)] == (1 if (n, k) == (0, 0) else 0) for n in range(N + 1) for k in range(Ky + 1))
    return R, ok


def index_rank(m, b, Rs, ctx, N, Ky):
    """sigma^{mb} I_m at the level of ranks: {(j,k): coefficient of q^j t^k}, from R_lam (dict lam->series).
    Valid for j <= -b*max(H_lam) + N ... (each lam contributes only through excess <= N)."""
    c = ctx.c
    out = defaultdict(lambda: ctx.K(0))
    limit = None
    for lam in partitions_of(m):
        key = tuple(lam)
        Rb = spow(Rs[key], b, N, Ky, one=ctx.K(1))
        H = H_of(lam)
        sc = (-1) ** (m * b) * c ** (b * legsum(lam))
        for (n, k), v in Rb.items():
            out[(n - b * H, k)] += sc * v
        top = N - b * H
        limit = top if limit is None else min(limit, top)
    return dict(out), limit
