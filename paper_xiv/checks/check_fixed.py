"""Controls for the oscillatory determinant correction, its phase and the two scales.
Run with Python 3 and SymPy.
"""
from fractions import Fraction as Q
from math import comb
import sympy as s

u, h, a, ax, t, d = s.symbols("u h a ax t d",real=True)
phi, phase, phase_x, v, vc, vx, vcx = s.symbols("phi phase phase_x v vc vx vcx",nonzero=True)
# h=n^(-1/2), phase=e^(in phi) times the unit root and kernel phases.
# phase_x is the derivative of the slow factor after removing the exponential.
H = h*a*phase
B = -s.I*phi*a*phase/h
delta = -s.I*phi*a**2
Hx = s.I*phi*a*phase/h+h*(ax*phase+a*phase_x)
pulled = vx+u*(Hx*vc+H*vcx)-u*u*delta*(v+u*H*vc)+u*B*(vc+u*h*a*v/phase)
assert s.expand(pulled-vx-u*h*((ax*phase+a*phase_x)*vc+a*phase*vcx-u*u*delta*a*phase*vc))==0
assert s.expand(B*h*a/phase-delta)==0
# The jet at the wall: a small first derivative alone fails for small d.
assert s.expand((t**2*d**2+t**3).subs(t,d**3)) == d**8+d**9
assert s.expand((t**2*d).subs(t,d**3)) == d**7
# Finite Fourier model for the d-linear moment correction; no elliptic inference.
for j in range(-9,10):
    assert s.simplify(sum(s.exp(2*s.pi*s.I*j*k/12).expand(complex=True)
                          for k in range(12))) == (12 if j==0 else 0)
# Check the two-by-two special unitary transition and homogeneous forms in the moving frame.
x,y=s.symbols("x y",real=True)
z=s.symbols("z", nonzero=True)
Hmat=s.Matrix([[x*z,s.I*y],[s.I*y,x/z]])
assert s.simplify(Hmat.det()-x*x-y*y)==0
def adj(M):
    return M.conjugate().T.subs(s.conjugate(z),1/z)
U=adj(Hmat.subs(z,1))*Hmat
assert (adj(U)*U-(x*x+y*y)**2*s.eye(2)).applyfunc(s.simplify)==s.zeros(2)
assert s.simplify(U.det()-(x*x+y*y)**2)==0
assert U.subs(z,1).applyfunc(s.simplify)==(x*x+y*y)*s.eye(2)
p=s.diag(z,1/z)
for sign in (-1,1):
    Qmat=s.Matrix([[0,1],[sign,0]])
    assert (p.T*Qmat*p-Qmat).applyfunc(s.simplify)==s.zeros(2)
# Differentiate the transition along the annular coordinate x'= -y, y'=x.
dx=lambda M: -y*M.diff(x)+x*M.diff(y)
assert s.simplify(s.trace(adj(U)*dx(U)))==0
for g in [3,4]:
    print("g =",g,"unrestricted parity ranks", [comb(2*g,k)-(comb(2*g,k-2) if k>=2 else 0)
                                                for k in range(1,g+1)])
ell, p, j=Q(255,8),4,Q(1,8)
assert 4*j*(ell+j)==p**2
print("Cancellation including the conjugate phase, orders 7/8/9, and 19 Fourier tests passed.")
print("Unitary annulus, trace-free connection change and reciprocal tensors verified.")
