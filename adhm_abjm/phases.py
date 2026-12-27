"""Rational check of the §5 conversions, off shell, with common Jacobians
and vector determinants cancelled. All lists consist of rational squares.
Run with python3 -B phases.py.
"""
from fractions import Fraction as F
from itertools import product
from math import prod


def sign(n):
    return -1 if n % 2 else 1


def chiral(r, U, V):
    return prod((r*i/j)/(1-(r*i/j)**2) for i in U for j in V)


roots = [F(2), F(3), F(5), F(1,30)]
a,b,c,d = (u*u for u in roots)
h = roots[0]*roots[1]
p = h*c
zeta = -p
t = (a,b,c*d)
assert prod(roots)==1 and h*h*c*d==1
assert c==-zeta/h and d==-1/(zeta*h)


def compare(N):
    # PZZ coordinates S and the inverted list Z.
    sr = [F(i) for i in (7,11,13,17)[:N]]
    zr = [1/i for i in sr]
    S,Z = [i*i for i in sr],[i*i for i in zr]
    for k,(s,z) in enumerate(zip(S,Z)):
        raw = (-1/zeta)/h*(s-h)/(s-1/h)*prod(
            (v-s/e)/(v-e*s) for i,v in enumerate(S) if k!=i for e in t)
        paper = sign(N)*p*(z-h)/(1-h*z)*prod(
            (z/v-e)/(1-e*z/v) for v in Z for e in t)
        assert raw*paper==1

    A,B,C = [chiral(r,zr,zr) for r in (*roots[:2],1/h)]
    U = prod(h/((1-h*z)*(1-h/z)) for z in Z)
    handle = sign(N)*C/(A*B*U)
    ph,px,pp = A*B*U/C**2, A/B, prod(-z for z in Z)
    adj = [chiral(r,sr,sr) for r in (*roots[:2],1/h)]
    fund = prod(h/((1-h*s)*(1-h/s)) for s in S)
    # Square roots of the two ABJM lists have the same product.
    xr = [F(i) for i in (19,23,29)[:N-1]]
    dr = [F(i) for i in (31,37,41)[:N-1]]
    xr.append(1/prod(xr,start=F(1)))
    dr.append(1/prod(dr,start=F(1)))
    X,D = [i*i for i in xr],[i*i for i in dr]
    factors = [chiral(r,xr,dr) if i<2 else chiral(r,dr,xr) for i,r in enumerate(roots)]
    den = [prod(y-r*r*x if i<2 else x-r*r*y for x in X for y in D)
           for i,r in enumerate(roots)]
    ga = sphere = 0
    for g,u,v,w in product(range(4),range(-2,3),range(-2,3),range(-2,3)):
        nh = (u+v,u-v,g-1-u+w,g-1-u-w)
        n1,n2,n3,nC = nh[0],nh[1],nh[2]+nh[3],-w
        assert sum(nh)==2*(g-1) and (n1+n2)%2==0
        raw = prod(S)**nC * fund**(-n3//2) * prod(
            factor**(n+1-g) for factor,n in zip(adj,(n1,n2,n3)))
        paper = handle**(g-1)*ph**u*px**v*pp**w
        assert paper==sign(N*(g-1+nC))*raw
        ga+=1
        if g:
            continue
        ns = [-n for n in nh]
        paper = prod(factor**(1-n) for factor,n in zip(factors,ns))
        rational = (prod(X)*prod(D))**N / prod(b0**(1-n) for b0,n in zip(den,ns))
        def prefactor(rr):
            return prod(r**(-N*N*n) for r,n in zip(rr,ns))
        assert paper==rational*prefactor(roots)
        for i in (2,3):
            rr=roots.copy()
            rr[i]=-rr[i]
            assert paper==sign(N*ns[2])*rational*prefactor(rr)
            sphere+=1
    return ga,sphere


if __name__ == "__main__":
    cases = [compare(N) for N in (1,2,3,4)]
    print("Ranks 1 to 4,",sum(a for a,b in cases),"ADHM phases and",
          sum(b for a,b in cases),"sphere root changes verified exactly")
