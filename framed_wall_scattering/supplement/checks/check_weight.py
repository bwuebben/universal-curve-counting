"""Exact Clifford checks for the hyperkähler link estimate. No spectrum computed."""
from itertools import product
from math import prod
from sympy import I, eye, zeros, SparseMatrix

# A left quaternionic frame. The entries use signs and 1-based indices.
L = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))

def left(a, k):
    v=L[a][k%4]
    return (1 if v>0 else -1), (k//4)*4+abs(v)-1

def clifford(d):
    n=1<<(d//2)
    G=[]
    for j in range(d):
        r=j//2
        # exterior generators plus or minus contraction in the monomial basis
        G.append(SparseMatrix(n,n,{(b^(1<<r),b):
                   (-1)**((b% (1<<r)).bit_count())*
                   (I*(-1)**((b>>r)&1) if j%2 else 1) for b in range(n)}))
    return G, SparseMatrix(eye(n)), SparseMatrix(zeros(n))

def test(d):
    g,u,z=clifford(d)
    def rot(a,k):
        sign,h=left(a,k)
        return sign*g[h]
    def triple(a,b,k):
        s,h=left(b,k)
        return s*rot(a,h)
    for i,j in product(range(d),repeat=2):
        assert g[i]*g[j]+g[j]*g[i]==(2*u if i==j else z)
    J=prod(g[:4])
    assert J==J.H and J*J==u
    T=[g[0]*g[i] for i in range(4)]
    plus=(u+J)/2
    H=[sum((g[j]*rot(a,j) for j in range(d)),z) for a in range(4)]
    dJ=[sum((prod(rot(i,k) if i==h else g[i] for i in range(4))
                   for h in range(4)),z) for k in range(1,d)]
    assert dJ[:3]==[z]*3
    hor=sum((g[0]*g[k]*dJ[k-1] for k in range(4,d)),z)
    target=J*((d-4)*u+6*(u-J)+sum((T[a]*H[a] for a in range(1,4)),z))
    assert hor==target
    assert hor!=target-12*J*(u-J)
    for a,b,c in ((1,2,3),(2,3,1),(3,1,2)):
        # The angular components of the two Ward identities, including
        # the scalar term from differentiating the vector field.
        assert sum((rot(l,j)*triple(a,l,j) for j,l in product(range(d),range(4))),z)==4*H[a]
        assert sum((rot(l,j)*triple(l,a,j) for j,l in product(range(d),range(4))),z)==z
        assert sum((g[l]*triple(l,a,0) for l in range(4)),z)==4*T[a]*plus
        assert {-I*h/4 for h in H[a].eigenvals()}==set(range(-d//4,d//4+1))
        assert T[a]*T[b]==T[c]*J
        def delta(k,i):
            return g[k]*g[i]+g[0]*rot(i,k)
        assert delta(a,a)==z and delta(a,b)==-2*T[c]*plus and delta(b,a)==2*T[c]*plus
        # Coefficient of L_c in S^2 after commutation. L_a L_b - L_b L_a = -2 L_c.
        coeff=sum((T[k]*delta(k,c) for k in range(1,4)),z)-2*T[a]*T[b]
        assert coeff*plus==2*T[c]*plus and coeff*plus!=-2*T[c]*plus
    print(f"R^{d}, complex spin dimension {u.rows}: Ward sums, weights, Casimir, dJ and wrong-sign controls passed.")

for dim in (4,8,12):
    test(dim)
