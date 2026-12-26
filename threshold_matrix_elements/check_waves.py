"""Charge obstructions, cone tensors, boundary and independent Fourier checks."""
from itertools import product
import sympy as s
from mpmath import mp

# Verify the leading harmonic form at the pole from the resolved radial coefficients.
R = s.symbols("R", positive=True)
X, Y = -(R-1)/(3*R), (R-1)**2/(24*R**2)
limits = [s.limit(t, R, s.oo) for t in [1+2*X, 2*(X+4*Y), 8*Y,
                                        R*X.diff(R), R*Y.diff(R)]]
assert limits == [s.Rational(1, 3),-s.Rational(1, 3),s.Rational(1, 3),0,0]

# Forms written in dbar{x},dbar{y} rows and dx,dy columns. X,Y now conjugate coordinates.
x, y, X, Y = s.symbols('x y X Y')
r2 = x*X+y*Y
J = s.Matrix([[0,1],[-1,0]])
V = [x*x/2, x*y/2, y*y/2]
S = [s.diag(0,1), -s.Matrix([[0,1],[1,0]])/2, s.diag(1,0)]
def contract(i,j):
    return S[j]*J.T*s.Matrix([V[i].diff(x),V[i].diff(y)])/3
def pair(A,B):
    return -sum(J[i,j]*J[k,l]*A[i,k]*B[j,l]
                for i,j,k,l in product(range(2),repeat=4))
def source(i,j):
    return s.Matrix([-Y,X])*contract(i,j).T
def primitive(i,j):
    return contract(i,j).subs({x:Y,y:-X}, simultaneous=True)/r2
def average(A):
    return A.applyfunc(lambda t: (t.expand().coeff(x).coeff(X)+t.expand().coeff(y).coeff(Y))/2)
def shell(i,j):
    return s.Matrix([x,y])*primitive(i,j).T/2
def mixed(i,j,k,l):
    return s.cancel(pair(shell(i,j),source(k,l))+pair(source(i,j),shell(k,l)))
for i,j in product(range(3),repeat=2):
    dbar = primitive(i,j).jacobian([X,Y]).T
    assert (dbar-source(i,j)/r2**2).applyfunc(s.cancel) == s.zeros(2)

# Test all 81 angular polarizations vs the independently known direct point.
counter = 0
for i,j,k,l in product(range(3),repeat=4):
    A,B,C,D = source(i,k),source(j,l),source(j,k),source(i,l)
    assert s.expand(pair(A,B)-pair(C,D)) == 0
    c0 = pair(average(A),average(B))-pair(average(C),average(D))
    direct = s.Integer(0)
    if i+j == k+l and 1 <= i+j <= 3:
        direct = (j-i)*(l-k)*[s.Rational(1,3),s.Rational(1,6),s.Rational(1,3)][i+j-1]/24
    assert c0 == -direct
    if (i,j,k,l) == (0,1,0,1):
        cross = (pair(A,average(B))+pair(average(A),B)-
                 pair(C,average(D))-pair(average(C),D))
        assert s.expand(cross-2*c0*r2)==0  # no angular remainder for this reading
    boundary = s.cancel((mixed(i,k,j,l)-mixed(j,k,i,l))/2)
    # Homogeneous numerator of degree two, restricted to the unit sphere.
    assert s.expand(boundary-r2*c0) == 0
    if direct:
        counter += 1
assert counter == 12
print("All 81 point vs angular means vs shell integrals passed, 12 nonzero.")

# Independent momentum integration from the two harmonic transforms for a sharp annulus.
# Integral J_1 = -J_0, integral J_3 = -J_0 - 2 J_2.
mp.dps = 32
def phi0(k,inner,outer):
    return mp.besselj(0,k*inner)-mp.besselj(0,k*outer)
def phi2(k,inner,outer):
    return phi0(k,inner,outer)+2*(mp.besselj(2,k*inner)-mp.besselj(2,k*outer))
def ratio(k,inner,outer):
    return (2*mp.besselj(1,k*inner)/(k*inner)-2*mp.besselj(1,k*outer)/(k*outer))**2
for inner,outer,K in [(1,5,mp.mpf('.6')),(1,25,mp.mpf('.8')),(1,100,mp.mpf('.1'))]:
    integral = mp.quad(lambda k: (phi0(k,inner,outer)**2-phi2(k,inner,outer)**2)/k,[0,K])
    assert abs(integral-ratio(K,inner,outer)) < mp.mpf('1e-26')
print("Independent Bessel quadrature on three finite annuli agrees to 26 decimals.")
for L in [100, 10000, 1000000, 100000000]:
    print("outer radius", L, "K=1/sqrt(L), continuum / point",mp.nstr(-ratio(1/mp.sqrt(L),1,L),12))
