"""A rank calculation on actual plane equations over F_31.
A test of the residual pair only. Nontorsion over a finite field is impossible.
The multiplicity conditions at blown-up points use Hasse derivatives.
"""
from itertools import product, combinations
from math import comb, prod
from functools import cache
from random import Random

p = 31
aff = list(product(range(p), repeat=2))


def kernel(rows):
    a = [list(row) for row in rows]
    n = len(a[0])
    piv = []
    for c in range(n):
        r = len(piv)
        hit = next((k for k in range(r,len(a)) if a[k][c] % p),None)
        if hit is None:
            continue
        a[r],a[hit]=a[hit],a[r]
        inv=pow(a[r][c],-1,p)
        a[r]=[v*inv%p for v in a[r]]
        for k in range(len(a)):
            if k!=r and a[k][c]:
                a[k]=[(x-a[k][c]*y)%p for x,y in zip(a[k],a[r])]
        piv.append(c)
    basis=[]
    for j in sorted(set(range(n))-set(piv)):
        v=[0]*n
        v[j]=1
        for k,c in enumerate(piv):
            v[c]=-a[k][j]%p
        basis.append(v)
    return basis


@cache
def monomials(d):
    return [(i,j) for i in range(d+1) for j in range(d+1-i)]


def row(d,pt,a=0,b=0):
    x,y=pt
    return [0 if i<a or j<b else
            (comb(i,a)*comb(j,b)*x**(i-a)*y**(j-b))%p for i,j in monomials(d)]


def sections(d,pts,mults):
    return kernel([row(d,q,a,b) for q,m in zip(pts,mults)
                   for a in range(m) for b in range(m-a)])


def values(d,B,q):
    ev=row(d,q)
    return tuple(sum(x*y for x,y in zip(f,ev))%p for f in B)


def project(v):
    t=next(x for x in v if x)
    return tuple(x*pow(t,-1,p)%p for x in v)


def smooth(cubics,ab):
    f=[(ab[1]*a-ab[0]*b)%p for a,b in zip(*cubics)]
    exps=[(i,j,3-i-j) for i,j in monomials(3)]
    for q in [(i,j,1) for i,j in aff]+[(1,j,0) for j in range(p)]+[(0,1,0)]:
        if not any(sum(c*e[k]*prod(t**(s-(l==k)) for l,(t,s) in enumerate(zip(q,e)))
                       for c,e in zip(f,exps) if e[k]) % p for k in range(3)):
            return False
    return True


def find():
    rng=Random(462)
    for trial in range(3000):
        eight=rng.sample(aff,8)
        cubics=sections(3,eight,[1]*8)
        if len(cubics)!=2:
            continue
        table={q:values(3,cubics,q) for q in aff}
        base=[q for q,v in table.items() if not any(v)]
        if len(base)!=9:
            continue
        # No line through three of the nine points. Thus no member of
        # the cubic pencil can contain a line, even over an extension.
        if any(kernel([row(1,z) for z in tr]) for tr in combinations(base,3)):
            continue
        node,=set(base)-set(eight)
        extra=rng.sample([q for q in aff if q not in base],2)
        if project(table[extra[0]])==project(table[extra[1]]):
            continue
        # An irreducible singular cubic has a unique singularity, hence
        # a rational one. Check all affine and infinite rational points.
        if not all(smooth(cubics,table[z]) for z in extra):
            continue
        pts=eight+extra
        branches=[[q for q in aff if q not in pts and
                   (q==node or project(table[q])==project(table[z]))] for z in extra]
        B=sections(9,pts,[3]*8+[2,2])
        if len(B)!=1 or not any(values(9,B,node)):
            continue
        residual=[[q for q in E if not any(values(9,B,q))] for E in branches]
        if list(map(len,residual))==[1,1]:
            return pts,node,branches,[r[0] for r in residual]
    raise RuntimeError("no configuration")


def test():
    pts,node,branches,pair=find()
    print("Eight base points",pts[:8],"additional points",pts[8:])
    print("Crossing",node,"residual pair",pair)
    C=sections(6,pts,[2]*8+[1,1])
    L=sections(12,pts,[4]*8+[2,2])
    assert (len(C),len(L))==(2,5)
    assert len({project(values(6,C,q)) for q in [node]+pair})==1
    proj=lambda q:project(values(12,L,q))
    assert len({proj(q) for q in [node]+pair})==1
    for i,E in enumerate(branches):
        assert {q for q in E if proj(q)==proj(node)}=={node,pair[i]}
        assert len(kernel([proj(q) for q in E]))==3
    assert len(kernel([proj(q) for E in branches for q in E]))==2
    dx,dy=[tuple(sum(a*b for a,b in zip(row(12,node,i,1-i),f))%p
                  for f in L) for i in range(2)]
    assert len(kernel([proj(node),dx,dy]))==2
    print("Shared projective image",proj(node))
    print("Two distinct lines, two independent differentials, residual pair verified.")


if __name__=="__main__":
    test()
