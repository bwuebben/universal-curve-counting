"""Hilb^n(C^2) numerics, general n (used for n = 2, 3).

Vertex: Dinkins-Smirnov arXiv:1908.01199 Sec. 4.4, summed over reverse plane partitions
with the summand in Section 2:
    v_mu(d) = prod_{w in U'_d} ((1 - q w)/(1 - hb w))^{m_w},   U'_d = (P(V_d) - P(V_0))/(1-q),
    P(V) = V - (1 - t1) V^* V,  V_d = sum_box x_box q^{d_box},  x_(m,n) = t1^{-(n-1)} t2^{-(m-1)}.
Conventions: t1 = a/s, t2 = 1/(a s), hb = s^2 = 1/(t1 t2) (DS (17)).
Box product: Pi_mu = prod_box phi(q w/hb)/phi(w), w = t1^{l} t2^{-arm-1}  (= Xi(q/hb,(N^-_mu)^*)).

Smirnov arXiv:1804.08779 Thm 4, with a branch-consistent theta: every argument is a monomial in
fixed basis variables with fixed logarithms, x^{1/2} := exp(log x / 2).
"""
import itertools
import mpmath as mp


def phi(x, q):
    return mp.qp(x, q)


# ---------- partitions ----------
def boxes(lam):  # 1-based (m,n): row m, column n
    return [(m + 1, n + 1) for m, row in enumerate(lam) for n in range(row)]


def armleg(lam):
    lamT = [sum(1 for r in lam if r > j) for j in range(lam[0])]
    return {(i + 1, j + 1): (lamT[j] - i - 1, row - j - 1) for i, row in enumerate(lam) for j in range(row)}


def rpps(lam, D):
    """reverse plane partitions (weakly increasing along rows and down columns) of size <= D"""
    bx = boxes(lam)
    out = []

    def rec(k, cur, tot):
        if k == len(bx):
            out.append(dict(cur))
            return
        m, n = bx[k]
        lo = 0
        if n > 1:
            lo = max(lo, cur[(m, n - 1)])
        if m > 1:
            lo = max(lo, cur[(m - 1, n)])
        for v in range(lo, D - tot + 1):
            # remaining boxes need at least v each? not necessarily (other rows); simple bound
            cur[(m, n)] = v
            rec(k + 1, cur, tot + v)
        cur.pop((m, n), None)

    rec(0, {}, 0)
    return [d for d in out if sum(d.values()) <= D]


# ---------- characters: dict (e1, e2, k) -> coeff, monomial t1^e1 t2^e2 q^k ----------
def char_add(A, B, c=1):
    C = dict(A)
    for k, v in B.items():
        C[k] = C.get(k, 0) + c * v
        if C[k] == 0:
            del C[k]
    return C


def char_mul(A, B):
    C = {}
    for (a1, a2, a3), x in A.items():
        for (b1, b2, b3), y in B.items():
            k = (a1 + b1, a2 + b2, a3 + b3)
            C[k] = C.get(k, 0) + x * y
    return {k: v for k, v in C.items() if v != 0}


def dual(A):
    return {(-a, -b, -c): v for (a, b, c), v in A.items()}


def Vchar(lam, d):
    return {(-(n - 1), -(m - 1), d[(m, n)]): 1 for (m, n) in boxes(lam)} if d else None


def Pchar(V):
    VV = char_mul(dual(V), V)
    t1VV = {(a + 1, b, c): v for (a, b, c), v in VV.items()}
    return char_add(char_add(V, VV, -1), t1VV, 1)


def Uprime(lam, d):
    V0 = {(-(n - 1), -(m - 1), 0): 1 for (m, n) in boxes(lam)}
    Vd = {}
    for (m, n) in boxes(lam):
        k = (-(n - 1), -(m - 1), d[(m, n)])
        Vd[k] = Vd.get(k, 0) + 1
    N = char_add(Pchar(Vd), Pchar(V0), -1)
    # divide by (1-q): group by (e1,e2)
    groups = {}
    for (a, b, c), v in N.items():
        groups.setdefault((a, b), {})[c] = v
    U = {}
    for (a, b), poly in groups.items():
        ks = sorted(poly)
        assert sum(poly.values()) == 0
        run = 0
        for k in range(ks[0], ks[-1]):
            run += poly.get(k, 0)
            if run:
                U[(a, b, k)] = run
    return U


class Vertex:
    """V_mu(a,z) as a polynomial in z with numeric coefficients, for fixed (a,s,q)."""

    def __init__(self, lam, D):
        self.lam = lam
        self.terms = [(sum(d.values()), Uprime(lam, d)) for d in rpps(lam, D)]

    def coeffs(self, a, s, q):
        t1 = a / s
        t2 = 1 / (a * s)
        hb = s * s
        D = max(k for k, _ in self.terms)
        c = [mp.mpc(0)] * (D + 1)
        for k, U in self.terms:
            v = mp.mpc(1)
            for (e1, e2, e3), m in U.items():
                w = t1**e1 * t2**e2 * q**e3
                v *= ((1 - q * w) / (1 - hb * w))**m
            c[k] += v
        return c

    def __call__(self, a, z, s, q):
        c = self.coeffs(a, s, q)
        return mp.polyval(c[::-1], z)


def boxprod(lam, a, s, q):
    t1 = a / s
    t2 = 1 / (a * s)
    hb = s * s
    r = mp.mpc(1)
    for (bx, (arm, leg)) in armleg(lam).items():
        w = t1**leg * t2**(-arm - 1)
        r *= phi(q * w / hb, q) / phi(w, q)
    return r


def Lnum(lam, a, s):
    """det V at the fixed point (Smirnov/DS O(1) weight)"""
    t1 = a / s
    t2 = 1 / (a * s)
    r = mp.mpc(1)
    for (m, n) in boxes(lam):
        r *= t1**(-(n - 1)) * t2**(-(m - 1))
    return r


# ---------- branch-consistent monomials ----------
class Mono:
    """monomial prod_k v_k^{e_k} over named basis variables with fixed logs"""
    L = {}

    def __init__(self, e=None):
        self.e = {k: v for k, v in (e or {}).items() if v != 0}

    def __mul__(self, o):
        e = dict(self.e)
        for k, v in o.e.items():
            e[k] = e.get(k, 0) + v
        return Mono(e)

    def __truediv__(self, o):
        return self * o.inv()

    def inv(self):
        return Mono({k: -v for k, v in self.e.items()})

    def __pow__(self, n):
        return Mono({k: v * n for k, v in self.e.items()})

    def log(self):
        return mp.fsum([v * Mono.L[k] for k, v in self.e.items()])

    def val(self):
        return mp.exp(self.log())

    def sqrt(self):
        return mp.exp(self.log() / 2)


def var(name):
    return Mono({name: 1})


def theta_m(m, q):
    """Smirnov (6): vartheta(x) = (x^{1/2}-x^{-1/2}) prod_{i>=1}(1-x q^i)(1-q^i/x), branch from Mono"""
    x = m.val()
    r = m.sqrt()
    return (r - 1 / r) * phi(q * x, q) * phi(q / x, q)


def phi2(xm, zm, q):
    """Smirnov (8): phi(x,z) = vartheta(xz)/(vartheta(x) vartheta(z))"""
    return theta_m(xm * zm, q) / (theta_m(xm, q) * theta_m(zm, q))


# ---------- Smirnov Theorem 4 ----------
def smirnov_data(lam):
    """box order by rho, tree (full skeleton, valid when lam has no 2x2 square), weights."""
    bx = boxes(lam)  # (i,j) = (row, column) in Smirnov's (i,j): monomial y^{i-1}x^{j-1}
    eps = mp.mpf(1) / 1000
    c = {b: b[0] - b[1] for b in bx}
    h = {b: b[0] + b[1] - 2 for b in bx}
    rho = {b: c[b] - eps * h[b] for b in bx}
    order = sorted(bx, key=lambda b: rho[b])
    # profile in Russian coordinates: f(x) at integer x
    def f(x):
        tops = [h[b] + 2 for b in bx if c[b] == x]
        return max(tops) if tops else abs(x)
    beta = {}
    for b in bx:
        x = c[b]
        l_, m_, r_ = f(x - 1), f(x), f(x + 1)
        if m_ > l_ and m_ > r_:
            beta[b] = 0  # maximum
        elif m_ < l_ and m_ < r_:
            beta[b] = 1  # minimum
        elif l_ < m_ < r_:
            beta[b] = 1  # increasing
        else:
            beta[b] = 0  # decreasing
    # tree: skeleton; assert it is a tree (no 2x2 squares)
    edges = []
    for b in bx:
        for nb in ((b[0] + 1, b[1]), (b[0], b[1] + 1)):
            if nb in bx:
                edges.append((b, nb))  # tail b (nearer root (1,1)), head nb
    assert len(edges) == len(bx) - 1, "skeleton is not a tree; Upsilon sum needed"
    children = {b: [e[1] for e in edges if e[0] == b] for b in bx}

    def sub(b):
        return 1 + sum(sub(ch) for ch in children[b])

    def vsub(b):
        return beta[b] + sum(vsub(ch) for ch in children[b])

    w = {e: sub(e[1]) for e in edges}
    v = {e: vsub(e[1]) for e in edges}
    root = (1, 1)
    vr = beta[root] + sum(v[e] for e in edges if e[0] == root)
    return order, rho, edges, w, v, vr, beta


def stab_restriction(lam, mu, q, eps_scale=mp.mpf('1e-30')):
    """Stab^{os}_C(lam) restricted to the fixed point mu (Smirnov Thm 4), using Mono variables
    'a','s','z' with Mono.L set by the caller; t1 = a s^{-1}, t2 = a^{-1} s^{-1}, hbar_Sm = s^{-2},
    z = Smirnov's Kaehler variable (Mono). Restriction by summing over orderings of mu's characters,
    each Chern root perturbed by a tiny distinct factor to resolve 0/0."""
    order, rho, edges, w, v, vr, beta = smirnov_data(lam)
    n = len(order)
    t1 = var('a') / var('s')
    t2 = (var('a') * var('s')).inv()
    hS = var('s')**(-2)
    z = var('z')
    phiw = {b: t1**(-(b[1] - 1)) * t2**(-(b[0] - 1)) for b in order}   # varphi^lam_box
    mu_chars = [t1**(-(nn - 1)) * t2**(-(mm - 1)) for (mm, nn) in boxes(mu)]
    idx = {b: k for k, b in enumerate(order)}
    tot = mp.mpc(0)
    for perm in itertools.permutations(range(n)):
        xs = []
        for k in range(n):
            pk = 'p%d' % k
            Mono.L[pk] = mp.log(1 + eps_scale * (k + 1) * mp.mpf('0.7317'))
            xs.append(mu_chars[perm[k]] * var(pk))
        # S^Ell_lam
        num = mp.mpc(1)
        den = mp.mpc(1)
        for i in range(n):
            bi = order[i]
            for j in range(n):
                bj = order[j]
                if rho[bj] > rho[bi] + 1:
                    num *= theta_m(xs[i] / xs[j] * t1, q)
                if rho[bj] < rho[bi] + 1:
                    num *= theta_m(xs[j] / xs[i] * t2, q)
                if rho[bi] < rho[bj]:
                    den *= theta_m(xs[i] / xs[j], q) * theta_m(xs[i] / xs[j] * hS, q)
            if rho[bi] <= 0:
                num *= theta_m(xs[i], q)
            else:
                num *= theta_m(t1 * t2 / xs[i], q)
        S = num / den
        # W^Ell (single tree, kappa = 0 since all edges point away from the root)
        r = idx[(1, 1)]
        W = phi2(xs[r], z**n * hS**vr, q)
        for e in edges:
            tl, hd = e
            arg = xs[idx[hd]] * phiw[tl] / (phiw[hd] * xs[idx[tl]])
            W *= phi2(arg, z**w[e] * hS**v[e], q)
        tot += S * W
    return tot
