# Exact check that the explicit pair (C, L) lies outside the closed sets
# S_A and S_B in the cubic-support appendix of the manuscript.
#
#   phi = |L^2|       (pencil of quartics with ord >= 2 at p_1..p_6)
#   psi = |L^4 K^-1|  (pencil of septics  with ord >= 4 at p_1..p_6)
#   S_B : some x with 2x <= a fibre of phi and 2x <= a fibre of psi
#   S_A : some reduced W = x1 + x2, in a common fibre of phi and of psi,
#         with h^0(L^3(-2W)) > 0
#
# Usage:  sage -python check_SA_SB.py [p]      (p = 0 means work over Q)
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sage.all import QQ, GF, PolynomialRing, matrix, Ideal, vector, ZZ
from pair import Pair, PTS
from f_choice import F_STR

p = int(sys.argv[1]) if len(sys.argv) > 1 else 32003
K = QQ if p == 0 else GF(p)
t0 = time.time()
def log(*a):
    print("[%6.1fs]" % (time.time() - t0), *a, flush=True)

R0 = PolynomialRing(QQ, 'X,Y,Z', order='degrevlex')
f_int = R0(F_STR)
P = Pair(K, f_int)
R = P.R
X, Y, Z = R.gens()
f = P.f
log("field", K, "  f =", f)

# --- basic data: smoothness, the line bundle, the two pencils
sing = Ideal([f] + [f.derivative(v) for v in (X, Y, Z)]).saturation(Ideal([X, Y, Z]))[0]
log("C smooth:", sing == Ideal([R(1)]))
log("six points distinct and on C:", len(set(PTS)) == 6 and all(P.faff(a, b) == 0 for a, b in PTS))
h0L = len(P.sections(2, [1] * 6))
s = P.sections(4, [2] * 6)
G = P.sections(6, [3] * 6)
u = P.sections(7, [4] * 6)
log("h0(L) =", h0L, " h0(L^2) =", len(s), " h0(L^3) =", len(G), " h0(L^4K^-1) =", len(u))
assert h0L == 0 and len(s) == 2 and len(G) == 4 and len(u) == 2
s0, s1 = s
u0, u1 = u

# --- local behaviour at the six points
def lead(g, i, k):
    ser = P.series(g, i)
    return ser.padded_list(P.prec)[k]

local = {}
for i in range(6):
    c0, c1 = lead(s0, i, 2), lead(s1, i, 2)
    d0, d1 = lead(u0, i, 4), lead(u1, i, 4)
    assert (c0, c1) != (0, 0) and (d0, d1) != (0, 0), "base point at p_%d" % (i + 1)
    a_i = c1 * s0 - c0 * s1          # the member of |L^2| through p_i
    v_i = d1 * u0 - d0 * u1          # the member of |L^4 K^-1| through p_i
    local[i] = (a_i, v_i)
    oa = [P.order(a_i, j) for j in range(6)]
    ov = [P.order(v_i, j) for j in range(6)]
    # multiplicity of p_j in the divisor of the section: ord - 2 resp. ord - 4
    ma = [o - 2 for o in oa]
    mv = [o - 4 for o in ov]
    log("p_%d: mult of p_j in phi-fibre through p_i:" % (i + 1), ma,
        " in psi-fibre:", mv)
    # S_B at p_i: 2 p_i in both fibres
    assert not (ma[i] >= 2 and mv[i] >= 2), "S_B at p_%d" % (i + 1)
    # pairs p_i + p_j in a common fibre
    for j in range(6):
        if j != i and ma[j] >= 1 and mv[j] >= 1:
            log("  candidate pair p_%d + p_%d (needs the h^0 check)" % (i + 1, j + 1))
            raise SystemExit("unexpected candidate")
log("no S_B point and no common-fibre pair among p_1..p_6")

pt_ideals = [Ideal([X - a * Z, Y - b * Z]) for (a, b) in PTS]
irr = Ideal([X, Y, Z])

def sat_all(I, extra):
    for J in [irr] + extra:
        I = I.saturation(J)[0]
    return I

# pairs p_i + Q, Q not among the p_j
for i in range(6):
    a_i, v_i = local[i]
    I = sat_all(Ideal([f, a_i, v_i]), pt_ideals)
    log("p_%d + Q: common points of the two fibres through p_%d off D:" % (i + 1, i + 1),
        "none" if I == Ideal([R(1)]) else I)
    assert I == Ideal([R(1)])

# --- the two pencils have no base points off D (at the p_i: checked above)
for name, (g0, g1) in [("|L^2|", (s0, s1)), ("|L^4K^-1|", (u0, u1))]:
    Ibase = sat_all(Ideal([f, g0, g1]), pt_ideals)
    log("base points of", name, "off D:", "none" if Ibase == Ideal([R(1)]) else Ibase)
    assert Ibase == Ideal([R(1)])

# --- S_B off D: common ramification points of phi and psi
def jac(a, b):
    M = matrix(R, [[g.derivative(v) for v in (X, Y, Z)] for g in (f, a, b)])
    return M.det()
Jphi, Jpsi = jac(s0, s1), jac(u0, u1)
Iram_phi = sat_all(Ideal([f, Jphi]), pt_ideals)
Iram_psi = sat_all(Ideal([f, Jpsi]), pt_ideals)
def npoints(I):
    chart = X + 2 * Y + 5 * Z
    at_infinity = (I + Ideal([chart])).saturation(irr)[0]
    assert at_infinity == Ideal([R(1)]), "ramification outside the affine chart"
    return (I + Ideal([chart - 1])).vector_space_dimension()
log("ramification points of phi off D (with mult.):", npoints(Iram_phi),
    "  of psi:", npoints(Iram_psi))
Ib = sat_all(Ideal([f, Jphi, Jpsi]), pt_ideals)
log("common ramification of phi and psi off D:", "none" if Ib == Ideal([R(1)]) else Ib)
assert Ib == Ideal([R(1)])

# --- S_A off D: pairs (P,Q), P != Q, in common fibres of phi and psi
S = PolynomialRing(K, 'X1,Y1,Z1,X2,Y2,Z2', order='degrevlex')
X1, Y1, Z1, X2, Y2, Z2 = S.gens()
def atP(g): return S(g(X1, Y1, Z1))
def atQ(g): return S(g(X2, Y2, Z2))
E = [atP(f), atQ(f),
     atP(s0) * atQ(s1) - atP(s1) * atQ(s0),
     atP(u0) * atQ(u1) - atP(u1) * atQ(u0)]
I = Ideal(E)
sats = [Ideal([X1, Y1, Z1]), Ideal([X2, Y2, Z2]),
        Ideal(matrix(S, [[X1, Y1, Z1], [X2, Y2, Z2]]).minors(2))]
sats += [Ideal([X1 - a * Z1, Y1 - b * Z1]) for (a, b) in PTS]
sats += [Ideal([X2 - a * Z2, Y2 - b * Z2]) for (a, b) in PTS]
for k, J in enumerate(sats):
    I = I.saturation(J)[0]
log("incidence of pairs computed; Krull dim of the bihomogeneous ideal:", I.dimension())
chart_P = X1 + 2 * Y1 + 5 * Z1
chart_Q = X2 + 2 * Y2 + 5 * Z2
for chart in (chart_P, chart_Q):
    at_infinity = (I + Ideal([chart])).saturation(sats[0])[0].saturation(sats[1])[0]
    assert at_infinity == Ideal([S(1)]), "common-fiber pair outside the affine chart"
Iaff = I + Ideal([chart_P - 1, chart_Q - 1])
npairs = Iaff.vector_space_dimension()
log("ordered pairs (P,Q) in common fibres, P != Q, off D (with mult.):", npairs)

# condition (i): 4x4 determinant of the conditions ord_P >= 2, ord_Q >= 2 on H^0(L^3)
def rows(pt, e):
    Xs, Ys, Zs = pt
    grad_f = [f.derivative(v)(Xs, Ys, Zs) for v in (X, Y, Z)]
    T = [grad_f[1] * e[2] - grad_f[2] * e[1],
         grad_f[2] * e[0] - grad_f[0] * e[2],
         grad_f[0] * e[1] - grad_f[1] * e[0]]       # tangent direction grad f x e
    r1 = [g(Xs, Ys, Zs) for g in G]
    r2 = [sum(g.derivative(v)(Xs, Ys, Zs) * T[k] for k, v in enumerate((X, Y, Z))) for g in G]
    return r1, r2
for e in ([1, 2, 5], [3, -1, 7]):
    a1, a2 = rows((X1, Y1, Z1), e)
    b1, b2 = rows((X2, Y2, Z2), e)
    Delta = matrix(S, [a1, a2, b1, b2]).det()
    # reduce Delta modulo the incidence before saturating (keeps degrees low)
    Gb = I.groebner_basis()
    Delta = Delta.reduce(Gb)
    Ifin = Ideal(list(Gb) + [Delta])
    Ifin = Ifin.saturation(sats[0])[0].saturation(sats[1])[0]
    empty = (Ifin == Ideal([S(1)]))
    log("tangent vector e =", e, ": determinant vanishes at no pair:", empty)
    if empty:
        log("RESULT: h^0(L^3(-2W)) = 0 for every common-fibre pair W off D")
        break
else:
    raise SystemExit("inconclusive")
log("RESULT: the pair lies outside S_A and S_B")
