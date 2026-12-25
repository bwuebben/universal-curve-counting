"""Exact checks of the local calculations in the elliptic pair paper.

uv run --no-project --with sympy python -B check_local.py
"""
import sympy as s

x,y,w,a,b,t,xi,z,h,r,d,alpha1,alpha2,u,v = s.symbols(
    'x y w a b t xi z h r d alpha1 alpha2 u v')
M = s.Matrix([[3,-4],[4,3]])/5
for matrix,k in [(M,s.Rational(12,25)), (M*s.diag(1,s.I),-s.I*12/25)]:
    assert matrix.H*matrix == s.eye(2)
    assert s.simplify(matrix[0,0]*matrix[1,0]/matrix.det() - k) == 0
print("Unitary gluings and exact constants passed")
# Normalize the two nonzero slopes at the limiting ribbon to 1 by a scale.
J = s.groebner([z*b,z*a*a,(1-z)*x,(1-z)*(b-a)],z,x,a,b,order="lex")
I = s.groebner([a*(b-a),x*b,b*(b-a)],x,a,b,order="lex")
assert s.groebner([g.as_expr() for g in J.polys if not g.as_expr().has(z)],x,a,b,order="lex") == I
K = s.groebner([x*b, x*a*a, a*(b-a),(b-a)**2],x,a,b,order="lex")
assert K == I
print("Limit of union equals intersection of ideals")
# Two last rows match 2 r y against r2+r1 y. First two match the first generator.
A,B,C = s.symbols("A B C")
T = s.Matrix([[alpha1-d,0,0,d-alpha2,A],[0,1,0,B,C],
              [0,0,0,0,-1],[2,0,0,-1,0]])
assert s.factor(T[:,[0,1,3,4]].det()**2-(alpha1+d-2*alpha2)**2) == 0
print("Maximal minor detects the matching equation")
# The monic relation for y on the punctured disc modulo epsilon^3.
e,h11,h12,h13,h20,h21,h22 = s.symbols("e h11 h12 h13 h20 h21 h22")
g = x*y*y + e*(h11*y+h12*y**2+h13*y**3) + e**2*(h20+h21*y+h22*y*y)
b1 = e*h11/x + e**2*(h21/x-h12*h11/x**2)
b0 = e**2*h20/x
rem = s.rem(g,y*y+b1*y+b0,y)
assert s.series(rem,e,0,3).removeO().expand()==0
assert s.expand(b1*b1/4-b0).coeff(e,2) == h11**2/(4*x**2)-h20/x
print("Centred square passed")
# At a generic point of the vertical component use the chart B=1.
cone = s.groebner([xi*t,xi**2,xi*u-t],t,xi,order="lex",domain=s.QQ.frac_field(u))
assert [f.as_expr() for f in cone.polys]==[t-xi*u,xi**2]
print("Vertical component has length two")
# The surface formula with the other partition a single box.
def crossing(shape):
    # Subtract the empty alphabet, then divide by s_(1)(y^rho).
    return s.expand(1+(y-1)*sum(y**(-i-1)*(y**width-1) for i,width in enumerate(shape)))
assert crossing((2,))==y**2-y+1/y
assert crossing((1,1))==1/y**2-1/y+y
assert crossing((2,))+crossing((1,1))==y**2+1/y**2
print("Row + column =", crossing((2,))+crossing((1,1)))
