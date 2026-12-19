"""Independent finite checks for main.tex, equations (13)–(26).

Run with Python 3.10 or newer, no packages. Matrices have output in rows.
The code constructs the two-factor cuts from the horizontal step and
the toroidal action on the axes, using the Hall triangle commutator to
construct every interior generator. The crossing is evaluated in the
original Macdonald bases, without the periodic matrices. A second test
uses the periodic matrices on the full tensor product to test the error
estimate at a specialization in a truncated p-adic ring.
"""

import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import factorial, gcd, prod

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("-M", type=int, default=4, help="maximal total degree and precision")
parser.add_argument("-r", type=int, default=3, help="number of runners")
parser.add_argument("--cuts-only", action="store_true", help="skip the full tensor test")
options = parser.parse_args()
M, r = options.M, options.r
assert M >= 1 and r >= 1
prime = 1000003
mod = prime ** (M + 1)
s0, c0 = 2, 3             # square roots
s, c, p = s0**2, c0**2, (s0*c0)**2
x = 7
ys = [11+2*i for i in range(r)]
print(f"M={M} r={r} mod={prime}^{M+1} s={s} c={c} x={x} y={ys}")


def power(u, n):
    return pow(u, n, mod)


def inv(u):
    return power(u, -1)


def bracket(t0, k):
    return (power(t0, k) - power(t0, -k)) % mod


def zeta(k):
    return (-k * bracket(s0*c0, k) * bracket(s0, k) * inv(bracket(c0, k))) % mod


# Sparse square matrices, and sparse vectors represented by dictionaries.
def diagonal(ds):
    return [{i: a % mod} if a % mod else {} for i, a in enumerate(ds)]


def unit(n):
    return diagonal([1] * n)


def zero(n):
    return [{} for _ in range(n)]


def scale(m, a):
    return [{j: b for j, v in row.items() if (b := a*v % mod)} for row in m]


def addrow(dest, src, a):
    for j, v in src.items():
        b = (dest.get(j, 0) + a*v) % mod
        if b:
            dest[j] = b
        else:
            dest.pop(j, None)


def add(m, n, a=1):
    result = [row.copy() for row in m]
    for i, row in enumerate(n):
        addrow(result[i], row, a)
    return result


def mul(m, n):
    result = zero(len(m))
    for i, row in enumerate(m):
        for j, v in row.items():
            addrow(result[i], n[j], v)
    return result


def transpose(m):
    result = zero(len(m))
    for i, row in enumerate(m):
        for j, v in row.items():
            result[j][i] = v
    return result


def tensor(m, n):
    d = len(n)
    return [{k*d+l: v*w % mod for k, v in a.items() for l, w in b.items()
             if v*w % mod} for a in m for b in n]


def conj(m, weights):
    return mul(diagonal(weights), mul(m, diagonal([inv(w) for w in weights])))


def compare(m, n, what, test=lambda i, j: True):
    for i, row in enumerate(add(m, n, -1)):
        for j, v in row.items():
            if test(i, j):
                raise AssertionError((what, i, j, v))


def partitions(n, largest):
    if not n:
        yield ()
    for a in range(1, min(n, largest)+1):
        for tail in partitions(n-a, a):
            yield (a,) + tail


parts = [u for n in range(M+1) for u in partitions(n, n)]
ix = {u: i for i, u in enumerate(parts)}
degrees = list(map(sum, parts))
npart = len(parts)
I = unit(npart)
active = list(product(range(npart), repeat=2))


def append(u, k):
    return tuple(sorted(u+(k,), reverse=True))


@cache
def monomial(u):
    """m_lambda in power sums, by multiplying m_tail by p_first."""
    if not u:
        return {0: 1}
    k, tail = u[0], u[1:]
    v = {ix[append(parts[j], k)]: a for j, a in monomial(tail).items()}
    for h in set(tail):
        i = tail.index(h)
        new = append(tail[:i]+tail[i+1:], k+h)
        addrow(v, monomial(new), -new.count(k+h))
    return scale([v], inv(u.count(k)))[0]


@cache
def basis(t):
    """Gram–Schmidt in increasing lexicographic order within each degree."""
    norms = [prod(factorial(m) * power(k*(1-power(p, k))*inv(1-power(t, k)), m)
                  for k, m in Counter(u).items()) % mod for u in parts]

    def scalar(v, w):
        return sum(b*norms[j]*w.get(j, 0) for j, b in v.items()) % mod

    rows, b = [], []  # P in p basis and reciprocal squared norms
    for u in parts:
        v = monomial(u).copy()
        for j, w in enumerate(rows):
            if degrees[j] == sum(u):
                addrow(v, w, -scalar(v, w)*b[j])
        rows.append(v)
        b.append(inv(scalar(v, v)))
    to_power = transpose(rows)
    to_P = mul(diagonal(b), mul(rows, diagonal(norms)))
    compare(mul(to_power, to_P), I, "basis inverse")
    return to_power, to_P, b


@cache
def translate(t, alphabet):
    """Translation by power-sum values alphabet[k-1], in the P basis."""
    mat = zero(npart)
    for j, u in enumerate(parts):
        for mask in range(1 << len(u)):
            keep = tuple(k for a, k in enumerate(u) if mask >> a & 1)
            val = prod(alphabet[k-1] for a, k in enumerate(u) if not mask >> a & 1)
            addrow(mat[ix[keep]], {j: val}, 1)
    to_power, to_P, _ = basis(t)
    return mul(to_P, mul(mat, to_power))


def adjoint(m, t):
    return conj(transpose(m), basis(t)[2])


@cache
def chi(i, t, k):
    return (1 + (power(t, k)-1)*sum(power(t, -k*j)*(power(p, k*a)-1)
                    for j, a in enumerate(parts[i], 1))) % mod


def step(t, u, e):
    """Unweighted steps by (7). Cauchy multiplication is adjoint to translation."""
    strip = translate(t, (1,)*M)
    if e:
        strip = adjoint(strip, t)
    m = zero(npart**2)
    for a, row in enumerate(strip):
        for b, value in row.items():
            v = tuple((chi(a, t, k) - power(t, -k*e)*chi(b, t, k))
                      * inv(power(t, k)-1) % mod for k in range(1, M+1))
            w = tuple((power(t, k*e)*chi(b, t, -k) - power(t, k)*chi(a, t, -k))
                      * inv(power(t, -k)-1) % mod for k in range(1, M+1))
            K = mul(adjoint(translate(u, v), u), translate(u, w))
            for i, line in enumerate(K):
                addrow(m[a*npart+i], {b*npart+j: val for j, val in line.items()}, value)
    return m


def swap(m):
    flip = [j*npart+i for i, j in active]
    return [{flip[j]: v for j, v in m[k].items()} for k in flip]


T = [step(s, c, e) for e in range(2)]
Tp = [swap(step(c, s, e)) for e in range(2)]
N = [power(c, degrees[a])*power(s, -degrees[b]) % mod for a, b in active]
NTp = [conj(m, N) for m in Tp]


@cache
def creation(t, k, sign):
    """Multiplication by p_k (+) or differentiation by p_k (−)."""
    to_power, to_P, _ = basis(t)
    mat = zero(npart)
    for j, u in enumerate(parts):
        if degrees[j] + k <= M:
            i = ix[append(u, k)]
            if sign > 0:
                mat[i][j] = 1
            else:
                mat[j][i] = parts[i].count(k)
    return mul(to_P, mul(mat, to_power))


@cache
def root(space, d, h, sign):
    """Torus generators from CE (9) and [P',P''] = −z₁ Q; W is an antiaction."""
    V = space == "V"
    if (d if V else h) > M:
        return zero(npart)
    if h == 0:
        if V:
            a = (bracket(s0, d)*power(bracket(s0, 1), -d) if sign > 0 else
                 d * bracket(s0*c0, d) * power(bracket(s0, 1), d))
            return scale(creation(s, d, sign), a)
        factor = (-power(c, -d)*bracket(s0, d)*power(bracket(s0, 1), -d)
                    * inv(1-power(c, -d)) if sign > 0 else
                  power(c, d)*bracket(s0, d)*power(bracket(s0, 1), d)
                    * inv(power(c, d)-1))
        return diagonal([factor*chi(j, c, -sign*d) for j in range(npart)])
    if d == 0:
        if V:
            return diagonal([-sign*power(c0, sign*h)*chi(j, s, -sign*h)
                             for j in range(npart)])
        a = (power(s0, -3*h)*bracket(s0*c0, h)*bracket(s0, h)*inv(1-power(p, -h))
             if sign > 0 else
             -power(s, h)*bracket(s0*c0, h)*bracket(s0, h)*h*inv(1-power(c, h)))
        return scale(creation(c, h, sign), a)
    k = gcd(d, h)
    D, H = d//k, h//k
    i, j = next((x, y) for x in range(D+1) for y in range(H+1) if x*H-y*D == 1)
    a, b = root(space, i, j, sign), root(space, d-i, h-j, sign)
    Q = scale(add(mul(a, b), mul(b, a), -1), (-1 if V else 1)*inv(zeta(1)))
    out = scale(Q, k)
    for j in range(1, k):
        v = root(space, j*D, j*H, sign)
        out = add(out, mul(v, hall(space, D, H, k-j, sign)), -bracket(c0, j))
    return scale(out, inv(bracket(c0, k)))


@cache
def hall(space, D, H, k, sign):
    if k == 0:
        return I
    out = zero(npart)
    for j in range(1, k+1):
        v = root(space, D*j, H*j, sign)
        out = add(out, mul(v, hall(space, D, H, k-j, sign)), bracket(c0, j))
    return scale(out, inv(k))


@cache
def oscillators(d, h):
    k = gcd(d, h)
    A = [root(a, d, h, 1) for a in ("V", "W")]
    l = [scale(root(a, d, h, -1), inv(-zeta(k)*bracket(t, j)))
         for a, t, j in (("V", c0, d), ("W", s0, h))]
    for i, j in enumerate((d, h)):
        comm = add(mul(l[i], A[i]), mul(A[i], l[i]), -1)
        compare(comm, I, ("Heisenberg", i, d, h), lambda a, b: degrees[b]+j <= M)
    return A, l


modes = sorted(product(range(1, M+1), repeat=2),
               key=lambda w: Fraction(w[1], w[0]), reverse=True)


def check_cuts():
    """Compute each J^- by the bilinear kernel change (15), with no periodic K."""
    J = T[0]
    for d, h in modes:
        A, l = oscillators(d, h)
        C, S, rho = power(c, d), power(s, h), power(s0, h)
        beta = -bracket(s0, h)
        av, aw = tensor(A[0], I), tensor(I, A[1])
        lv, lw = tensor(l[0], I), tensor(I, l[1])
        def interior(label):
            i, j = active[label]
            return degrees[i]+d <= M and degrees[j]+h <= M
        # Test both (14) equations, keeping the uncomputed labels out.
        compare(mul(J, add(av, aw, -rho)), mul(add(av, aw, -C*rho), J),
                ("positive cut", d, h), lambda i, j: interior(j))
        compare(mul(J, add(scale(lv, C-1), lw, beta*inv(S))),
                mul(add(scale(lv, (C-1)*inv(S)), lw, beta*inv(S)), J),
                ("negative cut", d, h), lambda i, j: interior(i))
        for a, b, factor in [(av, lw, beta), (aw, lv, rho*(C-1))]:
            term = J
            for j in range(1, M//max(d, h)+1):
                term = scale(mul(a, mul(term, b)), factor*inv(j))
                J = add(J, term)
    compare(J, NTp[0], "lower endpoint")
    print(f"two factors: {len(modes)} modes, both cut relations and all "
          f"{npart**4} endpoint entries agree")


check_cuts()
if options.cuts_only:
    raise SystemExit(0)


def tuples(left, cap):
    if not left:
        yield ()
    else:
        for i, a in enumerate(degrees):
            if a > cap:
                break
            for rest in tuples(left-1, cap-a):
                yield (i,)+rest


labels = list(tuples(r+1, M))
number = {v: i for i, v in enumerate(labels)}
n = len(labels)
degree = [sum(degrees[a] for a in v) for v in labels]
Id = unit(n)


def lift(m, a, pair=False):
    """Compress a one- or two-leg operator to total degree ≤ M."""
    result = zero(n)
    for i, u in enumerate(labels):
        for j, val in m[u[a]*npart+u[-1] if pair else u[a]].items():
            v = list(u)
            if pair:
                v[a], v[-1] = divmod(j, npart)
            else:
                v[a] = j
            k = number.get(tuple(v))
            if k is not None:
                result[i][k] = val
    return result


@cache
def mode_ops(d, h):
    A, l = oscillators(d, h)
    return [[lift(op[int(i == r)], i) for i in range(r+1)] for op in (A, l)]


def gamma(U, d, h):
    """Normal-ordered Taylor sum of exp(A (U−I) l)."""
    A, l = mode_ops(d, h)
    delta = add(U, unit(r+1), -1)
    term = result = Id
    for k in range(1, M//min(d, h)+1):
        right = [mul(term, b) for b in l]
        out = zero(n)
        for i, row in enumerate(delta):
            for j, v in row.items():
                out = add(out, mul(A[i], right[j]), v)
        term = scale(out, inv(k))
        result = add(result, term)
    return result


# The test shape has runner a equal to a single row of size 1+(a mod 3).
# Take the two successive visits ending at its last down step.
last = [r*(1+a % 3)+a for a in range(r)]


def count(t):
    assert t >= 0
    return int(t <= last[t % r])


def rem(t):
    return sum(count(t+i) for i in range(r))


def units(t, d, h):
    a = t % r
    ds = [1] * (r+1)
    ds[a] = power(x * power(c, rem(t+r)-rem(t)), d)
    ds[-1] = power(ys[a] * power(s, count(t+1)-count(t)), h)
    return ds


@cache
def generator(t, d, h, shift=False):
    """Formula (20) with (23) and the degree redistribution, in fixed labels.

    Interpret epsilon as prime. Set shift=True for the output of (25),
    using the shifted exponents before reducing modulo prime**(M+1).
    """
    w = t + int(shift)
    ids = [(w+i) % r for i in range(r)] + [r]
    C, S, rho = power(c, d), power(s, h), power(s0, h)
    beta = -bracket(s0, h)
    u = [1]
    for a in ids[:-1]:
        u.append(u[-1]*C*power(ys[a], h) % mod)
    z = u[-1]*power(x, -d) % mod
    delta = h-d
    floor = min(0, r*delta)
    denom = inv(power(prime, -floor) - z*power(prime, r*delta-floor))
    U = zero(r+1)

    def put(i, j, a, exponent):
        v = exponent-floor+delta*(int(i == r)-int(j == r))*int(shift)
        assert v >= 0
        U[ids[i]][ids[j]] = (U[ids[i]].get(ids[j], 0) + a*denom*power(prime, v)) % mod

    put(r, r, S, 0)
    put(r, r, -z, r*delta)
    for i in range(r):
        put(i, i, 1, 0)
        put(i, i, -z*inv(C), r*delta)
        put(i, r, beta*z*inv(C*u[i]), (r-i)*delta)
        put(r, i, rho*(1-C)*u[i], i*delta)
        for j in range(r):
            if i != j:
                put(i, j, (C-1)*inv(C*u[i])*u[j]*(z if i > j else 1),
                    (j-i+r*(i > j))*delta)
    B = [1] * (r+1)
    for i in range(r):
        B[ids[i]] = power(C, -rem(w+i))*power(S, -count(w+i)) % mod
    B[-1] = B[w % r]
    U = conj(U, B)
    return conj(U, units(t, d, h)) if shift else U


def test_matrices(G, H, a, e, d, h):
    C, S, rho = power(c, d), power(s, h), power(s0, h)
    beta = -bracket(s0, h)
    D, E = unit(r+1), unit(r+1)
    D[r][a], E[a][r] = -rho*(C-1) % mod, beta % mod
    R = [1] * (r+1)
    if e:
        R[a], R[r] = S, C
    h0 = conj(H, [inv(w) for w in R])
    compare(mul(D, h0), mul(G, E), "bilinear")
    b, ell = zero(r+1), zero(r+1)
    b[a][0], b[r][0] = beta % mod, (1-C) % mod
    ell[0][a], ell[0][r] = rho, 1
    compare(mul(G, b), b, "output line")
    compare(mul(ell, h0), ell, "input line")
    if e:
        Df, Ef = unit(r+1), unit(r+1)
        Df[a][r], Ef[r][a] = -beta*inv(C) % mod, (C-1)*inv(rho) % mod
        compare(mul(Df, H), mul(G, Ef), "downward bilinear")
        B = [1-C]*r + [1-S]
        bb, ll = zero(r+1), zero(r+1)
        bb[0][a], bb[0][r] = -beta*B[a] % mod, (1-inv(C))*B[r] % mod
        ll[a][0], ll[r][0] = inv(rho*B[a]), inv(B[r])
        compare(mul(bb, H), bb, "downward input line")
        compare(mul(G, ll), ll, "downward output line")


def check_bounds(A, B):
    for i, row in enumerate(A):
        for j, v in row.items():
            assert v % prime**max(0, degree[j]-degree[i]) == 0
    for i, row in enumerate(B):
        for j, v in row.items():
            assert v % prime**max(0, degree[i]-degree[j]) == 0


def check_full():
    """Modulo prime**(M+1−max(|I|,|J|)), truncation of substitutions is harmless.

    Any intermediate label above M would pay more than M−|I| on the
    G side, or more than M−|J| on the H side. On one mode, intermediate
    labels of the normal-ordered Taylor sum cannot exceed the larger
    endpoint degree. This tests (26) at the stated arithmetic point.
    """
    # For every retained ray, use ALL modes on which at least one
    # creation has degree <= M. All larger modes act trivially here.
    retained = [(k*d, k*h) for d, h in modes if gcd(d, h) == 1
                for k in range(1, M//min(d, h)+1)]
    checked = 0
    for a in range(r):
        for e in (0, 1):
            t = last[a] - (1-e)*r
            assert count(t)-count(t+r) == e
            Gs = Hs = Id
            for d, h in retained:
                G = generator(t, d, h)
                H = generator(t, d, h, True)
                test_matrices(G, H, a, e, d, h)
                g, hmat = gamma(G, d, h), gamma(H, d, h)
                check_bounds(g, hmat)
                Gs = mul(Gs, g)
                Hs = mul(Hs, hmat)
            check_bounds(Gs, Hs)
            left = mul(lift(T[e], a, True), Hs)
            right = mul(Gs, lift(NTp[e], a, True))
            for i, row in enumerate(add(left, right, -1)):
                for j, deg in enumerate(degree):
                    precision = M+1-max(deg,degree[i])
                    if precision > 0:
                        assert row.get(j, 0) % prime**precision == 0, (t, labels[i], labels[j])
                        checked += 1
    print(f"full tensor: {n} labels, {2*r} steps, {2*r*len(retained)} generator tests, "
          f"{checked} error entries agree")


check_full()
