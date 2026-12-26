"""Exact polynomial checks for 'Higgs rotations at a Fayet–Iliopoulos wall'.

Python 3, standard library. Work before Gauss projection in the U(2) model
with two handles. Keep all coordinates, momenta and the level symbolic.
The operators are linear in the Clifford generators. Anticommutators have
only scalar and Clifford-bivector parts, so no spin matrices are needed.
"""
from collections import defaultdict
from itertools import combinations_with_replacement, product

B = range(4)  # 1, i, j, k
IM = range(1, 4)
G = range(4)  # central circle, three su(2) basis vectors
R = range(2)
SIG = list(G)
X = list(range(4, 24))  # 3 adjoint coordinates, 2 framing coordinates over H
Y = [list(range(24 + 16*r, 40 + 16*r)) for r in R]
N = 56  # real coordinates, then their momenta, then the level t
T = 2*N
LAM, PSI, GAM, ETA = 0, 16, 36, 68  # first real Clifford indices
NF = 108


def mul(*args):
    """Return basis index and sign of a quaternion product."""
    u, sign = 0, 1
    for v in args:
        if v == 0:
            continue
        if u == v or (u and v != u and (v-u) % 3 != 1):
            sign = -sign
        u ^= v
    return u, sign


def bar(u):
    return -1 if u else 1


def left(j, k):
    u, sign = mul(k, j % 4)
    return j - j % 4 + u, sign


def generator(a, j):
    """Images (target coordinate, coefficient) of the j-th real basis vector.

    The adjoint representation has [T_i,T_j]=2 epsilon_ijk T_k.
    Framing uses negative right quaternion units and a commuting real
    rotation of the two quaternions. The diagonal (-1,-1) acts trivially.
    """
    if 16 <= j < 24:
        if a == 0:
            return [(j ^ 4, 1 if j < 20 else -1)]
        v, sign = mul(j % 4, a)
        return [(j - j % 4 + v, -sign)]
    colour = j // 4 if j < 16 else (j-24) // 4 % 4
    if a == 0 or colour == 0 or a == colour:
        return []
    v, sign = mul(a, colour)
    return [(j + 4*(v-colour), 2*sign)]


def operator():
    return [defaultdict(int) for _ in range(NF)]


def add(op, row, val, *indices):
    op[row][tuple(sorted(indices))] += val


def supercharge(s):
    """2 Q_s, with ell the unit central covector."""
    q = operator()
    for a in G:
        add(q, LAM+4*a+s, 2, N+a)
    z, sign = mul(1, s)
    add(q, LAM+z, 2*sign, T)
    for block, offset, ordinary in [(X, PSI, True)] + [
            (Y[r], GAM+16*r, False) for r in R]:
        def kinetic(j):
            target, sign = left(j, s)
            return offset + target - block[0], sign*(bar(s) if ordinary else 1)
        for j in block:
            row, sign = kinetic(j)
            add(q, row, 2*sign, N+j)
            for a in G:
                for u, coeff in generator(a, j):
                    row, sign = kinetic(u)
                    add(q, row, 2*sign*coeff, a, j)
                    for k in IM:
                        # Find the coordinate sent by I_k to the u-th basis line.
                        v, inv = left(u, k)
                        if ordinary:
                            b, sign = mul(k, s)
                            sign *= -1
                        else:
                            b, sign = mul(s, k)
                        add(q, LAM+4*a+b, -inv*coeff*sign, j, v)
                    if ordinary:
                        for r, b in product(R, B):
                            z, sign = mul(u % 4, s, b)
                            row = ETA+20*r+(u-X[0])//4*4+z
                            add(q, row, 2*coeff*bar(u % 4)*sign, j, Y[r][4*a+b])
    return q


def multiplier(s, k, b):
    """4 S_(s,I_k) using real component b."""
    op = operator()
    v, sign = mul(k, s)
    for a in G:
        add(op, LAM+4*a+v, 2*sign, a)
    for j in X:
        v, sign = mul(s, k, j % 4)
        add(op, PSI+(j-X[0])//4*4+v, bar(s)*sign, j)
    v, sign = mul(k, s, b)
    for r, a in product(R, G):
        add(op, GAM+16*r+4*a+v, 2*sign, Y[r][4*a+b])
    return op


def anticommutator(out, op, other):
    """Accumulate Weyl symbols. Keys () and (i,j) denote 1 and -i gamma_i gamma_j.

    The scalar symbol is the dot product. In the bivector we need only
    commutators [p_k,h]=-i d_k h since momentum coefficients are constant.
    """
    for row in range(NF):
        for a, x in op[row].items():
            for b, y in other[row].items():
                out[(), tuple(sorted(a+b))] += x*y
    for deriv, func in ((op, other), (other, op)):
        p = defaultdict(list)
        for i, terms in enumerate(deriv):
            for a, coef in terms.items():
                if len(a) == 1 and N <= a[0] < 2*N:
                    p[a[0]-N].append((i, coef))
        for j, terms in enumerate(func):
            for a, coef in terms.items():
                for pos, k in enumerate(a):
                    for i, h in p.get(k, ()):
                        if i == j:
                            continue
                        key = (min(i, j), max(i, j)), a[:pos]+a[pos+1:]
                        out[key] += (1 if i < j else -1)*coef*h


def expected(k):
    """8(J_k + 2 delta_{k1} t sigma_0)."""
    out = {}
    if k == 1:
        out[(), (0, T)] = 16
    for j in X:
        v, sign = left(j, k)
        out[(), (j, N+v)] = 8*sign
    for j in list(range(LAM, PSI)) + list(range(GAM, ETA)):
        v, sign = left(j, k)
        if v < j:
            out[(v, j), ()] = -8*sign
    return out


def nonzero(d):
    return {k: v for k, v in d.items() if v}


def run():
    qs = [supercharge(s) for s in B]
    common = None
    for s, u in combinations_with_replacement(B, 2):
        out = defaultdict(int)
        anticommutator(out, qs[s], qs[u])
        if s == u and common is None:
            common = nonzero(out)
        assert nonzero(out) == (common if s == u else {}), (s, u)
    print("Four identical squares and six vanishing mixed anticommutators.")
    print("Nonzero terms in the common symbol:", len(common))
    for k, b in product(IM, B):
        out = defaultdict(int)
        for s in B:
            anticommutator(out, qs[s], multiplier(s, k, b))
        assert nonzero(out) == expected(k), (k, b)
    print("All 12 rotation identities, including the scalar, orbital and spin terms.")
    for h, x, gauge, parity in [(-1,-1,1,1), (-1,1,-1,1), (1,1,1,1),
                                (-1,1,1,-1), (1,-1,1,-1), (1,1,-1,-1)]:
        assert h == parity*x*gauge
    for eps in (-1, 1):
        assert not all(eps*(-1)**j*mult >= 0 for j, mult in [(0, 4), (2, -2)])
    # chi_2 = z^2-1, chi_3 = z^3-2z in z = 2-w.
    for w in range(5):  # determines polynomials of degree <=4
        z = 2-w
        assert w*(4-2*(z*z-1)) == -2*w+8*w*w-2*w**3
        assert -w*(z**3-2*z) == -4*w+10*w**2-6*w**3+w**4
    print("Centre signs, both parity conventions and spatial polynomials verified.")


if __name__ == "__main__":
    run()
