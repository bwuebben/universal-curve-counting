"""Check the Dolbeault adjoint in holomorphic coordinates, independently of the radial variation."""
import sympy as sp

z, Z, w, W, R = sp.symbols('z Z w W R')
a, b, c = sp.symbols('a b c')
h = 1 + z*Z
u = h*h*w*W
# R is an independent variable during differentiation, R^2=1+4u.
def d(f, x):
    return f.diff(x) + (2*u.diff(x)/R)*f.diff(R)

def axis(f):
    return f.subs({z:0, Z:0}, simultaneous=True)

def reduce_axis(f):
    return sp.factor(axis(f).subs(W, (R*R-1)/(4*w)))

def sym(p, q):
    return sp.Matrix([p[0]*q[0], p[0]*q[1]+p[1]*q[0], p[1]*q[1]])

X, Y = [sp.Function(s)(R) for s in ("X","Y")]
F = X/u
G = Y/u**2
A = (a+b*Z+c*Z**2)/h
B = b+2*c*Z-2*z*A
k, K = 2*w*Z/h, 2*W*z/h
p = sp.Matrix([1/h, 0])
l = sp.Matrix([h*k, h])
potential = F*h*W*A*sym(p,l) + G*(h*W)**2*B*sym(l,l)
alpha = [d(potential,Z) + A/h*sym(p,p), d(potential,W)]
assert all(sp.expand(f)==0 for f in (d(alpha[0],W)-d(alpha[1],Z)))
# The metric on vectors is conjugate-linear in the first input, det=1.
metric = sp.Matrix([[R/h**2 + h**2*k*K/R, h**2*K/R], [h**2*k/R, h**2/R]])
assert sp.cancel(metric.det()-1) == 0
anti = sp.Matrix([[metric[1,1], -metric[0,1]], [-metric[1,0], metric[0,0]]])
hol = anti.T
E = sp.Matrix([[1,0,0], [0,sp.Rational(1,2),0], [0,sp.Rational(1,2),0], [0,0,1]])
S = E.T*sp.kronecker_product(hol,hol)*E
# Apply product rule at z=0 before simplifying to avoid expression swell.
def at(M):
    return M.applyfunc(axis)

adjoint = sp.zeros(3,1)
for j,x in enumerate((z,w)):
    for i in range(2):
        adjoint += (axis(d(anti[j,i],x))*at(S)*at(alpha[i])
                    +axis(anti[j,i])*(at(d(S,x))*at(alpha[i])+at(S)*at(d(alpha[i],x))))
den = R**2-1
ex = X.diff(R,2)-(1+2*X)/R**2-2*(X+4*Y)/den
ey = (16*R**2*Y.diff(R)/den).diff(R)-8*(X+4*Y)/den-32*R**2*Y/den**2
pred = sp.Matrix([0,2*W*a*ex/R,W**2*b*ey/R])
res = (adjoint-pred).applyfunc(reduce_axis)
print("divergence residual",res)
assert res == sp.zeros(3,1)
for term in (ex,ey):
    val=term.subs({X:-(R-1)/(3*R),Y:(R-1)**2/(24*R**2)})
    assert sp.factor(val.doit())==0
print("closed and coclosed for all three binary quadratics")
