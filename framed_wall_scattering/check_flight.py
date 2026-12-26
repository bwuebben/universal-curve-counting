"""Independent finite checks for §§7.3 and 8. No simulation of the full U(2) system."""
import sympy as s

g, h, p, xi, a = s.symbols('g h P xi kappa')
K = s.Matrix([[5, 6*g], [6*h, 8]])
source = s.Matrix([1, h])
gram = s.factor((s.Matrix([[1, g]])*K.inv()*source)[0])
assert s.cancel(gram - (8-7*g*h)/(40-36*g*h)) == 0
bound = (8-7*p)/(40-36*p)
assert s.cancel(bound.diff(p)-8/(40-36*p)**2) == 0
assert bound.subs(p,s.Rational(8,9)) == s.Rational(2,9)
# General two-state trial, its coefficient in the weak anticommutator and its overlap.
b = (1-xi)/(s.sqrt(a)*(a-xi))
assert s.simplify(b*(a-xi)*s.sqrt(a)-(1-xi)) == 0
transform = (1-b*2*s.sqrt(a)/(1+a))/(a**2-1)
assert s.simplify(transform-(a+2-xi)/((a+1)**2*(a-xi))) == 0
print('Coupled-state Gram determinant, variational bound and limiting transform passed.')

v, r, k = s.symbols('v r k', positive=True)
n, d = [s.integrate(2*s.exp(-2*r)*fn(k*r)*s.sqrt(2/s.pi),(r,0,s.oo))
        for fn in (s.cos, s.sin)]
assert s.simplify(d-k*n/2) == 0
pn = s.simplify(2*n.subs(k,2*v)**2)
pd = s.simplify(2*d.subs(k,2*v)**2)
assert s.simplify(pd-v**2*pn) == 0
for density, sign in [(pn,1),(pd,-1)]:
    assert s.integrate(density,(v,0,s.oo)) == 1
    assert s.simplify(s.integrate(density,(v,0,1))-s.S.Half-sign/s.pi) == 0
assert s.simplify(s.integrate(-s.I*d*n,(k,0,s.oo))+2*s.I/s.pi) == 0
print('Even and odd extensions, flight masses and speed bins, coherent scalar overlap passed.')

pauli = (s.Matrix([[0,1],[1,0]]),s.Matrix([[0,-s.I],[s.I,0]]),s.diag(1,-1))
for m in (-1,1):
    x,y,z=[(s.eye(2)+m*mat)/2 for mat in pauli]
    assert s.trace(x*z*y)==(1-s.I*m)/4  # oriented octant
    for i,P in enumerate((x,y,z)):
        for j,mat in enumerate(pauli):
            for sign in (-1,1):
                assert s.trace(P*(s.eye(2)+sign*mat)/2) == s.Rational(1+sign*m*(i==j),2)
print('Three-axis conditional probabilities and phase orientation passed.')

# Antiunitary fixing the 108 real generators. In a Pauli string realization
# gamma_odd is real, gamma_even imaginary. J is product(even) times conjugation.
for slots in (2, 54):
    for index in range(2 * slots):
        imag = index % 2
        assert (-1)**(imag + slots - imag) == 1
    assert (-1)**(slots + slots*(slots-1)//2) == -1
# Check the relative Q signs after unfolding Gamma within each pair of modes.
velocity = pauli[0]
reflection = pauli[2]
for ray in (-1, 1):
    D = ray * velocity
    plus, minus = (s.eye(2)+D)/2, (s.eye(2)-D)/2
    for sign, positive, negative in ((1, plus, reflection*minus),
                                     (-1, reflection*minus, plus)):
        assert positive * (sign*D) == positive
        assert negative * (sign*D) == -negative
        assert positive.H*positive + negative.H*negative == s.eye(2)
# Extremal scalar law retained by all tilts. A pure separated scalar is
# precisely the degenerate case for which the radial estimate alone fails.
x, ratio, c = s.symbols('x ratio c', positive=True)
assert s.simplify(ratio**2*s.integrate(c*x*s.exp(-ratio*x),(x,0,s.oo))-c) == 0
assert s.integrate((x-1)*c*x*s.exp(-x),(x,0,s.oo)) == c
print('Real Clifford signs, two velocity rows and a degenerate tilt law passed.')

# Compressions to the two preparation spaces, in order m = -1, +1.
a, em, ep = s.symbols('a em ep', positive=True)
Z = s.diag(-1, -1, -1, 1, 1, 1)
P = (s.eye(6)-Z)/2
S = -Z/(4*a)
assert s.eye(6)/2 + 2*a*S == P
D = (1-em)*P + ep*(s.eye(6)-P)
assert D*Z == Z*D
assert (D-P).eigenvals() == {-em:3,ep:3}
print("Compression of the first moment and the two wrong-ray errors passed.")
