"""Rank-one chart in bracket-one units. Exact symbols, no spectral multiplicity claims."""
from check_cone import linear, cart, rows
from check_corner import sp, mul, bar, fast, slow, N, w, inner
from itertools import product

Q=sp.Matrix
E=sp.eye(4)

def qm(x,y):
    r=sp.zeros(4,1)
    for i,j in product(range(4),repeat=2):
        k,s=mul(i,j)
        r[k]+=s*x[i]*y[j]
    return r

def conj(x):
    return sp.diag(1,-1,-1,-1)*x

def row_action():
    # Right rotation at the longer of two rows, compare the squared defect
    # times |u|^2 with 4 times the Gram determinant.
    u=Q([2,-1,3,1])
    for i in (1,2,3):
        I=E[:,i]
        L=qm(qm(u,I),conj(u))/u.dot(u)
        assert L.dot(L)==1 and not L[0] and qm(L,u)==qm(u,I)
        D=Q.hstack(*[qm(E[:,j],I)-qm(L,E[:,j]) for j in range(4)])
        gap=4*(u.dot(u)*E-u*u.T)-u.dot(u)*D.T*D
        assert gap.eigenvals()=={0:3,4*u.dot(u):1}
    print("Three right rotations at (2,-1,3,1), other row arbitrary: sharp area bound.")

def compare_masses():
    # Independent of any frame connection. Compare raw terms sorted by the
    # number of fast coordinates with the active Clifford summand.
    active=[i for i,v in enumerate(inner(0)) if v]
    assert len(active)==24
    spec=[*range(48,52),*range(64,68),*range(76,80),*range(96,100)]
    assert set(active).isdisjoint(spec) and len(rows)==72
    from collections import Counter
    for l in range(4):
        count=Counter()
        for a in rows:
            for ij,k in w["supercharge"](l)[a].items():
                if len(ij)!=2 or not k or not set(ij)<=fast|slow|{36}:
                    continue
                n=sum(j in fast for j in ij)
                block="active" if a in active else "spectator" if a in spec else "heavy"
                if n==1:
                    assert block!="active",(l,a,ij)
                    if set(ij)&set(range(44,52)):
                        assert block=="spectator"
                if n==0:
                    assert block=="active"
                if n==2 and block=="spectator":
                    assert not any(j in range(44,52) for j in ij)
                count[n,block]+=1
        if not l:
            print("Mass coefficients by fast degree and output",sorted(count.items()))
            first=count
        assert count==first
    print("All four Cartesian symbols: no degree-one mass in the 24 active Clifford labels.")

def chart(L,s,b,w1,w2):
    # Real derivative of the coordinate map at fast coordinates zero.
    # Y3=(L,0). The local frame has first row v/|v| and, to first
    # order, second row (-conj(delta v2)/L,1).
    fast_labels=sorted(fast)
    slow_labels=sorted(slow)
    var_v=[*range(36,40), *range(52,56)]
    cols=fast_labels+slow_labels+var_v
    J=sp.zeros(39)
    for i,l in enumerate(cols):
        J[cart.index(l),i]=1
    value={3:s,36:L,**dict(zip(range(12,16),b))}
    for i,a in enumerate((w1,w2)):
        value.update(dict(zip(range(44+4*i,48+4*i),a)))
        J[cart.index(1+i),37+i]=s
        for j in range(4):
            J[cart.index(4+4*i+j),37+i]=b[j]
            J[cart.index(52+j),37+i]=-a[j]
            for k in range(4):
                J[cart.index(28+4*i+k),33+j]=-qm(a,conj(E[:,j]))[k]/L
        J[cart.index(28+4*i),37+i]=L
    M=Q([[w1.dot(w1),w1.dot(w2)],[w1.dot(w2),w2.dot(w2)]])
    assert abs(J.det())==L**2*(sp.eye(2)-M/L**2).det()
    dual=J.inv().T
    p,A=linear(value)
    # Cartesian Clifford covectors in the effective chart. A 16-pair
    # oscillator has 16 coordinate columns and 16 covector columns.
    P=p*dual
    mass=A[:,[cart.index(i) for i in fast_labels]]
    osc=Q.hstack(P[:,:16],mass)
    active=[rows.index(i) for i,v in enumerate(inner(0)) if v]
    spectators=[rows.index(i) for i in (*range(48,52),*range(64,68),*range(76,80),*range(96,100))]
    assert osc[active,:]==sp.zeros(24,32) and osc.rank()==32
    assert P[:,16:29]==p[:,[cart.index(i) for i in slow_labels]]
    # Compare with solving the tilt equations (30). This also tests
    # keeping the w p_h term rather than rotating only the momentum vector v.
    for j in range(37):
        f=sp.eye(39)[:,j]
        cov=dict(zip(cols,f[:37,0]))
        base=Q([cov[k] for k in var_v[4:]])
        free=[]
        for i,a in enumerate((w1,w2)):
            h=Q([0,*(cov[28+4*i+k] for k in (1,2,3))])
            base+=qm(conj(h),a)/L
            free.append((-s*cov[1+i]-sum(b[k]*cov[4+4*i+k] for k in range(4)))/L)
        x=(sp.eye(2)-M/L**2).inv()*(Q(free)+Q([a.dot(base)/L for a in (w1,w2)]))
        pv=base+(x[0]*w1+x[1]*w2)/L
        assert dual[[cart.index(i) for i in (28,32)],j]==x
        assert dual[[cart.index(i) for i in var_v[4:]],j]==pv
    lost=osc[spectators,:]
    if any(w1) or any(w2):
        assert lost.rank()>0
    else:
        assert lost.rank()==0
    print("Chart at",L,s,list(w1),list(w2),"density",abs(J.det()),
          "normal rank",osc.rank(),"spectator mixing rank",lost.rank())

if __name__=="__main__":
    row_action()
    compare_masses()
    z=sp.zeros(4,1)
    for sample in [(8,0,z,z,z),
                   (8,0,z,Q([2,0,0,0]),z),
                   (9,-2,Q([1,2,0,-1]),Q([1,-1,0,1]),Q([-1,1,1,0])),
                   (11,2,Q([-2,0,1,1]),Q([1,1,2,-1]),Q([-1,-1,-2,1]))]:
        chart(sp.Integer(sample[0]),*sample[1:])
