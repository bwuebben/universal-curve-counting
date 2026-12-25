"""Exact polynomial verification of (hook), without a series truncation."""
from sympy.polys.rings import ring
from sympy.polys.domains import ZZ

R, q, t, u, v = ring("q,t,u,v", ZZ)
# u,v stand for u_1 + u_1^-1, u_2 + u_2^-1 respectively.
A, V, S = u + v, 1 + u*v, u*u + v*v + u*v - 2

def box(i, j, l=1):
    x, y = q**(l*(1+i+j))*t**(l*max(i-j, 0)), t**(l*max(j-i, 0))
    a, b = (u, v) if l == 1 else (u**3 - 3*u, v**3 - 3*v)
    num = t**l*(x*x + a*x*y + y*y)*(x*x + b*x*y + y*y)
    den = x*y*(y - x*t**l)*(y*t**l - x)
    return num, den

boxes = [box(0, 0), box(1, 0), box(0, 1), box(2, 0),
         box(0, 2), box(1, 1), box(0, 0, 3)]
def clear(*ids):
    p = R.one
    for i, (num, den) in enumerate(boxes):
        k = ids.count(i)
        p *= num**k * den**((3 if i == 0 else 1)-k)
    return p

def term(a, r=0):
    # chi_a times both signs of t^r, shifted by q^5 t^3
    return sum(q**(5+i) for i in range(-a, a+1, 2)) * (
        t**3 if not r else t**(3+r) + t**(3-r))

table = (term(4)+term(2)+2*term(0)+A*(term(3)+term(1))+V*term(2)+S*term(0)
         +term(3,1)+term(1,1)+A*(term(2,1)+term(0,1))+V*term(1,1)
         +term(2,2)+A*term(3,2)+term(5,3))
cleared = 3*(clear(0,3,1)+clear(0,4,2)+clear(0,0,5)
             -clear(0,0,1)-clear(0,0,2))+clear(0,0,0)-clear(6)
assert q**5*t**3*cleared == 3*clear(0)*table
print("Cleared polynomial identity verified in ZZ[q,t,u,v].", len(cleared), "monomials.")
