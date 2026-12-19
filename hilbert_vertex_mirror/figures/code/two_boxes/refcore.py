"""Vertex weights from Dinkins and Smirnov, arXiv:1908.01199, Section 4.

Conventions (Dinkins-Smirnov):
  box (m, n): row m, column n, 1-based, n <= lambda_m;  weight x = t1^-(n-1) t2^-(m-1)
  hbar^-1 = t1 t2
  l(box) = lambda_m - n,  a(box) = lambda'_n - m,  h = l + a + 1
  V_lambda(z) = sum over reverse plane partitions d of z^|d| v_lambda(d),
  v_lambda(d) = prod_i (hbar x_i)_{d_i}/(q x_i)_{d_i}
                prod_{i,j} (hbar t1 x_i/x_j)_{D}/(q t1 x_i/x_j)_{D} * (q x_i/x_j)_{D}/(hbar x_i/x_j)_{D},
                D = d_i - d_j,   (a)_n = phi(a)/phi(a q^n).
Variables of the paper:  y = 1/t2,  t1 = y/hbar.
"""

# ----------------------------------------------------------------------------- combinatorics

def partitions(n, maxpart=None):
    if maxpart is None or maxpart > n:
        maxpart = n
    if n == 0:
        yield ()
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def conjugate(lam):
    if not lam:
        return ()
    return tuple(sum(1 for p in lam if p > i) for i in range(lam[0]))


def nfun(lam):
    """n(lambda) = sum_i (i-1) lambda_i."""
    return sum(i * p for i, p in enumerate(lam))


def boxes(lam):
    """list of boxes (m, n), row m, column n, 1-based, in reading order."""
    return [(m + 1, n + 1) for m, p in enumerate(lam) for n in range(p)]


def arm_leg(lam):
    """for each box (reading order): (l, a) in the notation of Dinkins-Smirnov:
    l = lambda_m - n (boxes to the right), a = lambda'_n - m (boxes below)."""
    lc = conjugate(lam)
    return [(lam[m - 1] - n, lc[n - 1] - m) for (m, n) in boxes(lam)]


def delta(lam):
    return nfun(lam) - nfun(conjugate(lam))


def dominates(lam, mu):
    """lam >= mu in dominance order (same size)."""
    s = t = 0
    for i in range(max(len(lam), len(mu))):
        s += lam[i] if i < len(lam) else 0
        t += mu[i] if i < len(mu) else 0
        if s < t:
            return False
    return True


def rpps(lam, D):
    """all reverse plane partitions of shape lam (weakly increasing along rows and columns)
    with total <= D, as tuples in the reading order of boxes(lam)."""
    bx = boxes(lam)
    idx = {b: i for i, b in enumerate(bx)}
    nb = len(bx)
    out = []
    d = [0] * nb

    def rec(i, remaining):
        if i == nb:
            out.append(tuple(d))
            return
        (m, n) = bx[i]
        lo = 0
        if (m, n - 1) in idx:
            lo = max(lo, d[idx[(m, n - 1)]])
        if (m - 1, n) in idx:
            lo = max(lo, d[idx[(m - 1, n)]])
        # every later box is >= 0, so only need lo <= remaining
        for v in range(lo, remaining + 1):
            d[i] = v
            rec(i + 1, remaining - v)
        d[i] = 0

    rec(0, D)
    return out


# ----------------------------------------------------------------------------- vertex, generic field

class Field:
    """minimal arithmetic interface: values of t1, t2, q; mul, inv, one."""

    def __init__(self, t1, t2, q, mul, inv, one, sub):
        self.t1, self.t2, self.q = t1, t2, q
        self.mul, self.inv, self.one, self.sub = mul, inv, one, sub
        self._pw = {}
        self._poch = {}

    def power(self, base_name, e):
        key = (base_name, e)
        if key not in self._pw:
            b = {'t1': self.t1, 't2': self.t2, 'q': self.q}[base_name]
            if e < 0:
                b = self.inv(b)
                e = -e
            r = self.one
            for _ in range(e):
                r = self.mul(r, b)
            self._pw[key] = r
        return self._pw[key]

    def mono(self, a, b, c):
        """t1^a t2^b q^c"""
        return self.mul(self.mul(self.power('t1', a), self.power('t2', b)), self.power('q', c))

    def poch(self, a, b, c, n):
        """(A)_n for A = t1^a t2^b q^c;  n >= 0: prod_{k<n}(1 - A q^k);  n < 0: 1/prod_{k=1}^{-n}(1 - A q^-k)."""
        key = (a, b, c, n)
        if key in self._poch:
            return self._poch[key]
        r = self.one
        if n > 0:
            for k in range(n):
                r = self.mul(r, self.sub(self.one, self.mono(a, b, c + k)))
        elif n < 0:
            for k in range(1, -n + 1):
                r = self.mul(r, self.sub(self.one, self.mono(a, b, c - k)))
            r = self.inv(r)
        self._poch[key] = r
        return r


def v_term(F, lam, d):
    """v_lambda(d) from the printed product of [DS, 4.4]; hbar = t1^-1 t2^-1.
    Only called for reverse plane partitions (no vanishing factor)."""
    bx = boxes(lam)
    num = F.one
    den = F.one
    ex = [(-(n - 1), -(m - 1)) for (m, n) in bx]          # exponents of x_i in (t1, t2)
    for i, (a, b) in enumerate(ex):
        # (hbar x_i)_{d_i} / (q x_i)_{d_i}
        num = F.mul(num, F.poch(a - 1, b - 1, 0, d[i]))
        den = F.mul(den, F.poch(a, b, 1, d[i]))
    for i, (a, b) in enumerate(ex):
        for j, (a2, b2) in enumerate(ex):
            D = d[i] - d[j]
            if D == 0:
                continue
            ra, rb = a - a2, b - b2                       # x_i / x_j
            # (hbar t1 r)_D / (q t1 r)_D * (q r)_D / (hbar r)_D
            num = F.mul(num, F.poch(ra, rb - 1, 0, D))    # hbar t1 r = t2^-1 r
            den = F.mul(den, F.poch(ra + 1, rb, 1, D))    # q t1 r
            num = F.mul(num, F.poch(ra, rb, 1, D))        # q r
            den = F.mul(den, F.poch(ra - 1, rb - 1, 0, D))  # hbar r
    return F.mul(num, F.inv(den))


def vertex_coeffs(F, lam, D):
    """coefficients c_0..c_D of V_lambda(z) = sum_m c_m z^m."""
    zero = F.sub(F.one, F.one)
    c = [zero] * (D + 1)
    for d in rpps(lam, D):
        m = sum(d)
        c[m] = c[m] - (zero - v_term(F, lam, d)) if False else _add(F, c[m], v_term(F, lam, d))
    return c


def _add(F, x, y):
    # x + y = x - (0 - y)
    zero = F.sub(F.one, F.one)
    return F.sub(x, F.sub(zero, y))


def modp_field(p, t1, t2, q):
    return Field(t1 % p, t2 % p, q % p,
                 mul=lambda x, y: (x * y) % p,
                 inv=lambda x: pow(x, p - 2, p),
                 one=1,
                 sub=lambda x, y: (x - y) % p)


def mp_field(t1, t2, q):
    import mpmath as mp
    return Field(mp.mpc(t1), mp.mpc(t2), mp.mpc(q),
                 mul=lambda x, y: x * y,
                 inv=lambda x: 1 / x,
                 one=mp.mpc(1),
                 sub=lambda x, y: x - y)


# ----------------------------------------------------------------------------- the same term from the character U'_d

def char_add(c, key, m):
    c[key] = c.get(key, 0) + m
    if c[key] == 0:
        del c[key]


def char_mul(c1, c2):
    out = {}
    for (k1, m1) in c1.items():
        for (k2, m2) in c2.items():
            char_add(out, tuple(a + b for a, b in zip(k1, k2)), m1 * m2)
    return out


def char_dual(c):
    return {tuple(-a for a in k): m for k, m in c.items()}


def char_lin(c1, s, c2):
    out = dict(c1)
    for k, m in c2.items():
        char_add(out, k, s * m)
    return out


def U_prime(lam, d):
    """U'_d = (P(V_d) - P(V_0))/(1-q),  P(V) = V - (1 - t1) V^* V,  V_d = sum x_box q^{d_box};
    characters are dicts {(e_t1, e_t2, e_q): multiplicity}."""
    bx = boxes(lam)

    def P(dd):
        V = {}
        for (m, n), e in zip(bx, dd):
            char_add(V, (-(n - 1), -(m - 1), e), 1)
        VV = char_mul(char_dual(V), V)
        one_minus_t1 = {(0, 0, 0): 1, (1, 0, 0): -1}
        return char_lin(V, -1, char_mul(one_minus_t1, VV))

    diff = char_lin(P(d), -1, P([0] * len(bx)))
    # divide by (1 - q): for each (e_t1, e_t2), prefix sums in the q-exponent
    by = {}
    for (a, b, c), m in diff.items():
        by.setdefault((a, b), {})[c] = m
    out = {}
    for (a, b), col in by.items():
        ks = sorted(col)
        s = 0
        for k in range(ks[0], ks[-1] + 1):
            s += col.get(k, 0)
            if s:
                out[(a, b, k)] = s
        assert s == 0, "not divisible by 1-q"
    return out


def v_term_from_U(F, lam, d):
    """prod_{w in U'_d} ((1 - q w)/(1 - hbar w))^{m_w}."""
    num = F.one
    den = F.one
    for (a, b, c), m in U_prime(lam, d).items():
        f_num = F.sub(F.one, F.mono(a, b, c + 1))          # 1 - q w
        f_den = F.sub(F.one, F.mono(a - 1, b - 1, c))      # 1 - hbar w
        for _ in range(abs(m)):
            if m > 0:
                num = F.mul(num, f_num)
                den = F.mul(den, f_den)
            else:
                num = F.mul(num, f_den)
                den = F.mul(den, f_num)
    return F.mul(num, F.inv(den))
