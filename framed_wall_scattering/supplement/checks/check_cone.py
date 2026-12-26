"""Oscillators at the twisted cone, and linear changes of commuting slice."""
from check_corner import sp, w, N
from itertools import product

sigma = [1,2,3]
ordinary = list(range(4,16))
twisted = [*range(28,40), *range(44,56)]
cart = sigma+ordinary+twisted
rows = [*range(4,28), *range(40,52), *range(56,80), *range(88,100)]
assert (len(cart),len(rows))==(39,72)
U = w["supercharge"](0)
def linear(base):
    p=sp.zeros(len(rows),len(cart))
    A=p.copy()
    for i,r in enumerate(rows):
        for key,k in U[r].items():
            if len(key)==1 and key[0]-N in cart:
                assert k%2==0
                p[i,cart.index(key[0]-N)]=k//2
            if len(key)==2 and set(key)<=set(cart):
                assert k%4==0
                a,b=key
                A[i,cart.index(a)]+=k//4*base.get(b,0)
                A[i,cart.index(b)]+=k//4*base.get(a,0)
    assert p.T*p==sp.eye(39)
    return p,A

def normal():
    # Y rows (w,0,v), v=(a,0), w=(0,t), two arbitrary positive lengths.
    a,t=sp.symbols("a t",positive=True)
    p,A=linear({36:a,44:t})
    sig=A[:,:3]
    fermi=A[:,3:15]
    moment=A[:,15:]
    inertia=sp.diag(a*a,a*a+t*t,t*t)
    assert sig.T*sig==inertia
    assert fermi.T*fermi==sp.kronecker_product(inertia,sp.eye(4))
    imag=[rows.index(4*i+j) for i,j in product((1,2,3),(1,2,3))]
    dnu=moment[imag,:]
    assert dnu*dnu.T==sp.kronecker_product(inertia,sp.eye(3))
    assert moment.T*moment==dnu.T*dnu
    I=sp.eye(3)
    n=sp.diag(sp.eye(15),dnu.T)
    assert (A*n).T*p*n==sp.zeros(24)
    assert sig.T*fermi==sp.zeros(3,12) and sig.T*moment==sp.zeros(3,24)
    assert fermi.T*moment==sp.zeros(12,24)
    # Compute actual complementary projector on 24 eta labels.
    F=fermi[-24:,:]
    P=sp.simplify(sp.eye(24)-F*(F.T*F).inv()*F.T)
    assert sp.simplify(sp.trace(P))==12
    # All middle row labels are removed, even as t goes to zero.
    middle=[*range(4,8), *range(16,20)]
    assert P[middle,:]==sp.zeros(8,24)
    Q=P.subs(t,0)
    assert Q*Q==Q and sp.trace(Q)==12
    assert all(z.is_finite for z in Q)
    assert 24-F.subs(t,0).rank()==16
    print("Cone at (w,0,v) with two symbolic lengths: 24 orthogonal oscillator pairs.")
    print("Fermi complement: rank 12, smooth limiting rank 12. Setting w=0 first gives 16.")
    for L,T,rank in ((5,3,24),(3,3,24),(5,0,16)):
        assert A.subs({a:L,t:T}).rank()==rank
        print("lengths",(L,T),"rank of potential derivative",rank)
    # Verify at non-coordinate rows by independent rational column and row choices.
    base={36:1,37:2,38:3,39:4,44:2,45:1,46:-3,47:-1}
    p,A=linear(base)
    assert A.rank()==24 and A[:,3:15].T*A[:,3:15]==sp.kronecker_product(sp.diag(30,45,15),sp.eye(4))

def pivots():
    # All four choices of ordinary real coordinate as the colour direction.
    # Compare the complete derivative of the Cartesian potential on both slices.
    z=sp.Matrix([2,3,-5,4,6,7,-11,0,1,4,8,2,-1])
    labels=[[1+i,*range(4+4*i,8+4*i),*range(28+4*i,32+4*i),
             *range(44+4*i,48+4*i)] for i in range(3)]
    p,A=linear(dict(zip(labels[2],z)))
    for row in (0,1):
        D=A[:,[cart.index(k) for k in labels[row]]]
        assert D*z==sp.zeros(72,1)
        for j in range(1,5):
            domain=[i for i in range(13) if i!=j]
            target=list(range(1,13))
            fill=sp.eye(13)[:,domain]
            proj=sp.eye(13)-z*sp.eye(13)[0,:]/z[0]
            chart=(proj*fill)[target,:]
            assert abs(chart.det())==abs(z[j]/z[0])
            assert D*fill==D[:,target]*chart
            p_j=fill-sp.eye(13)[:,j]*z.T*fill/z[j]
            p_s=sp.eye(13)[:,target]-sp.eye(13)[:,0]*z.T[:,target]/z[0]
            assert p_j==p_s*chart.inv().T
    print("Both rows and four ordinary pivots: determinant, lifted momenta and full mass matrices.")

if __name__=="__main__":
    normal()
    pivots()
