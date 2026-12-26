"""Exact controls for point, cycle and surface descent on the genus-two ten."""
from itertools import product
import sympy as sp

# Stable threefold. Measure coefficients of H^j, with integral H^3 = 4.
x, r = sp.symbols("x r")
tangent = (6*sp.exp(x) - 1 - 2*sp.exp(2*x)).series(x, 0, 4).removeO()
adjoint = (1 + sp.exp(r) + sp.exp(-r)).series(r, 0, 5).removeO()
T0, P0 = tangent.coeff(x, 1)/4, -tangent.coeff(x, 2)/4
factor = 16*adjoint.coeff(r, 4)/adjoint.coeff(r, 2)**2
square = -tangent.coeff(x, 3)/factor
handles = (2*T0*P0-square)/2
assert T0**3 == T0*P0 == sp.Rational(1, 8)
assert square/T0**3 == 10 and handles/T0**3 == -4
print("Stable periods T^3, TP, pushforward D^2, sum of two ordered handles:",
      4*T0**3, 4*T0*P0, 4*square, 4*handles)

# Obtain sl2 brackets from the three Hamiltonians, independently of the matrices.
z, w = sp.symbols("z w")
V = (-z**2, 2*z, sp.Integer(1))
def bracket(g, k):
    p, q = w*V[g], w*V[k]
    expr = sp.expand(p.diff(w)*q.diff(z)-p.diff(z)*q.diff(w)).coeff(w, 1)
    return sp.Matrix([-expr.coeff(z, 2), expr.coeff(z, 1)/2, expr.coeff(z, 0)])

e, h, f = range(3)
omega = sp.diag(*[sp.Matrix([[0, 1], [-1, 0]])]*2)
kappa = sp.Matrix([[0, 0, 1], [0, 2, 0], [1, 0, 0]])
eye = sp.eye(10)
O, K, W = eye[:, :3], eye[:, 3:6], eye[:, 6:]
D = K*O.T
J = [sp.diag(sp.Matrix.hstack(*(bracket(g, q) for q in range(3))),
             sp.Matrix.hstack(*(bracket(g, q) for q in range(3))),
             sp.zeros(4)) for g in range(3)]
S = [J[e]+D/3, J[h], J[f]]
M = [a*D for a in J]
T, P = S[e], M[e]
v, X = O[:, f], K[:, f]
y, t = T*v, T**3*v
assert t == -2*K[:, e] and P*v == T*X and P*y == T**2*X == t
assert P*X == sp.zeros(10, 1) and T*P == T**3
assert sp.Matrix.hstack(v, y, X, T*y, T*X, t, W).rank() == 10
def moment(a):
    return sum((a[k]*M[k] for k in range(3)), sp.zeros(10))

for g, k in product(range(3), repeat=2):
    assert S[g]*M[k]-M[k]*S[g] == moment(bracket(g, k))
print("All 9 surface-point brackets and the point, surface and cube relations passed.")

b = sp.symbols("b")
def cycle(g, i):
    return W[:, i]*kappa[g, :]*O.T + 2*b*K[:, g]*omega[i, :]*W.T

L = [[cycle(g, i) for i in range(4)] for g in range(3)]
for g, k, i, j in product(range(3), range(3), range(4), range(4)):
    a, c = L[g][i], L[k][j]
    assert a*c+c*a == b*omega[i, j]*moment(bracket(g, k))
total = sum((L[e][i]*L[e][i+1]*v for i in [0, 2]), sp.zeros(10, 1))
assert total == -2*b*t
assert sp.solve(list(total - handles/T0**3*t), b) == {b: 2}
assert total.subs(b, 1) == -2*t and total.subs(b, 2) == -4*t
print("All 144 cycle brackets passed symbolically. With s=1 the sum is -2*b times t.")
print("Equal coefficients give -2, matching the stable periods requires b=2.")

# Elimination in the proof, independent of this matrix ansatz. Set B_i y = sum R_ki n_k.
s = sp.symbols("s", nonzero=True)
R = sp.Matrix(4, 4, sp.symbols("R:16"))
eqs = list(-2*s*R.T*omega + 4*s**2*omega)
sol = sp.solve(eqs, list(R), dict=True)
assert len(sol) == 1 and R.subs(sol[0]) == 2*s*sp.eye(4)
G = sp.Matrix(4, 4, sp.symbols("G:16"))
sol2 = sp.solve(list(G*R.subs(sol[0])+2*b*omega), list(G), dict=True)
assert len(sol2) == 1 and G.subs(sol2[0]) == -(b/s)*omega
print("Nondegenerate pairing forces B_i y=2*s*n_i and A_i A_j v=-(b/s)*Omega_ij*t.")

# Independent realization from the resolved periods. The basis is alpha_{z^i},
# its bilinear dual in the conjugate triplet, and four oriented neutral lines.
u = sp.symbols("u", nonnegative=True)
d = sp.diag(*(sp.integrate(u**i/(1+u)**4, (u, 0, sp.oo)) for i in range(3)))
point_radial = sp.integrate((u-1)*(2*u+3)/(36*u**4), (u, 1, sp.oo))
neutral = sp.integrate(u**(-2)/2, (u, 1, sp.oo))
assert point_radial == sp.Rational(1, 24) and neutral == sp.Rational(1, 2)

def moment_entry(Vg, i, j):
    degree = i+j-1
    if degree not in range(3):
        return 0
    return point_radial*(j-i)*Vg.coeff(z, degree)*d[degree, degree]

rot, mult, fermions = [], [], []
for g in range(3):
    coeff = sp.Matrix([V[g].coeff(z, k) for k in range(3)])
    ad = sp.Matrix(3, 3, lambda i, j: sp.expand(
        V[g]*sp.diff(z**j, z) - z**j*sp.diff(V[g], z)).coeff(z, i))
    action = -d.inv()*ad.T*d
    rot.append(O*action*O.T - K*action.T*K.T)
    mult.append(K*sp.Matrix(3, 3, lambda i, j: moment_entry(V[g], i, j))*O.T)
    fermions.append([W[:, i]*coeff.T*d*O.T +
                     neutral*K*d*coeff*omega[i, :]*W.T for i in range(4)])

# Solve for the scalar transfer from all three weak multiplications.
coeffs = sp.symbols("d:9")
transfer = K*sp.Matrix(3, 3, coeffs)*O.T
eqs = [entry for g in range(3) for entry in rot[g]*transfer-mult[g]]
solution = sp.solve(eqs, coeffs, dict=True)
assert len(solution) == 1 and len(solution[0]) == 9
transfer = transfer.subs(solution[0])
assert transfer.rank() == 3 and transfer**2 == sp.zeros(10)
assert all(transfer*rot[g] == mult[g] for g in range(3))
raised = rot[e]+transfer/3
bottom = O[:, 2]
top = raised**3*bottom
assert top == mult[e]*raised*bottom and top == -K[:, 2]/36
assert fermions[e][0]*fermions[e][1]*bottom == K[:, 2]/18

# Intertwine every operator by a single map, built from a cyclic basis.
def frame(start, scalar, raising, slants):
    return sp.Matrix.hstack(start, raising*start, raising**2*start,
                            scalar*start, raising*scalar*start, raising**2*scalar*start,
                            *(op*start for op in slants))
geometric = frame(v, D, J[e], L[e])
resolved = frame(bottom, transfer, rot[e], fermions[e])
assert resolved.rank() == geometric.rank() == 10
comparison = resolved * geometric.inv()
assert comparison*T == raised*comparison
for g in range(3):
    assert comparison*J[g] == rot[g]*comparison
    assert comparison*M[g] == mult[g]*comparison
    for i in range(4):
        assert comparison*L[g][i].subs(b, 2) == fermions[g][i]*comparison
print("Resolved periods give 1/18 for one ordered handle and -1/36 for the top.")
print("One rank-ten change of basis matches 3 rotations, 3 points, 12 cycles and corrected T.")
