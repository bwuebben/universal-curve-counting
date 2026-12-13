"""Change between evaluated bases by two independent constructions, over ZZ[X]."""
from functools import lru_cache
from sage.all import ZZ, PolynomialRing, PowerSeriesRing

N=7
R=PolynomialRing(ZZ,'X')
X=R.gen()
S=PowerSeriesRing(R,'z',default_prec=N+1)
z=S.gen()
unit=S.one().add_bigoh(N+1)

def shapes(n,lim):
    if not n:
        yield ()
    for a in range(min(n,lim),0,-1):
        for seq in shapes(n-a,a):
            yield (a,)+seq

@lru_cache(None)
def weight(i):
    if i==0:
        return R(0)
    if i==1:
        return X
    return 2-(2-X)*(2-weight(i-1))+(2-weight(i-2))

@lru_cache(None)
def cluster(t,limit):
    v=unit
    for d in range(1,limit+1):
        for s in shapes(d,d):
            p=R(1)
            for i,a in enumerate(s):
                for j in range(a):
                    p*=weight(a-j+sum(b>j for b in s[i+1:]))
            v+=p**t*z**d
    return v

@lru_cache(None)
def particle(t,limit):
    # Exponentiate the rational logarithm by its differential recursion.
    b=[R(1)]
    for d in range(1,limit+1):
        a=sum(weight(i)**t*b[d-i] for i in range(1,d+1))
        assert all(c%d==0 for c in a.list())
        b.append(R([c//d for c in a.list()]))
    return S(b).add_bigoh(N+1)

def expand(f,target):
    g=unit
    factors=0
    for d in range(1,N+1):
        rem=(f/g)[d]
        for t,c in enumerate(rem.list()):
            if c:
                g*=target(t,N//d)(z**d).add_bigoh(N+1)**c
                factors+=1
        assert (f-g).valuation()>d
    assert f==g
    return factors

totals=[]
for t in range(4):
    a=cluster(t,N)
    p=particle(t,N)
    for d in range(1,N+1):
        assert a[d].degree()<=t*d*(d+1)//2 and a[d]%(X**(t*d))==0
    totals.append((expand(a,particle),expand(p,cluster)))
print('Nonzero exponents through degree seven, genera 1..4, clusters to particles and converse:',totals)
a=cluster(0,N)
b=a*a(z**5)
assert a[2]==2 and particle(0,N)[2]==1 and (b-a).valuation()==5
assert a[5]==7 and b[5]==8
print('Elliptic baseline:',a.list())
print('Fifth substitution:',b.list())
