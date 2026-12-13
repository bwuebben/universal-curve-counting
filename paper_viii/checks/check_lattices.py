"""Compare lattice enumeration with hooks, tangent characters and signed polarizations."""
from collections import Counter
from itertools import product

def parts(n, top):
    if n == 0:
        yield ()
    for a in range(min(n,top),0,-1):
        for tail in parts(n-a,a):
            yield (a,)+tail

def arrays(boxes,left,w):
    if len(w)==len(boxes):
        yield dict(w)
        return
    i,j=boxes[len(w)]
    for a in range(max(w.get((i-1,j),0),w.get((i,j-1),0)),left+1):
        w[i,j]=a
        yield from arrays(boxes,left-a,w)
        del w[i,j]

def tangent(boxes):
    # V + xy V* - V*V(1-x)(1-y) in plane point weights.
    c=Counter()
    for i,j in boxes:
        c[-j,-i]+=1
        c[j+1,i+1]+=1
        for u,v in boxes:
            for e,f in product([0,1],repeat=2):
                c[j-v+e,i-u+f]-=(-1)**(e+f)
    return {a:b for a,b in c.items() if b}

def sign_and_tangent(w):
    # Actual character change P(E)-P(V), in function weights X,Y.
    c=Counter()
    for (i,j),a in w.items():
        for h in range(1,a+1):
            c[j+h,i+h]+=1
        for (u,v),b in w.items():
            diff=a-b
            for h in range(min(0,diff)+1,max(0,diff)+1):
                for e in [0,1]:
                    c[j-v-e+h,i-u+h]+=(-1)**(e+1)*(1 if diff>0 else -1)
        # Induction by the previous generator annihilates every candidate.
        for d in range(1,min(i,j)+1):
            assert w[i,j-1]+d>w[i-d,j-d]
    assert c[0,0]==0 and sum(c.values())==sum(w.values())
    supp=set(c)|{(-x,-y) for x,y in c}
    pos=sum(c[x,y]-c[-x,-y] for x,y in supp if (y-x,x)>(0,0))
    assert (pos-sum(w.values()))%2==0

max_k=8
diagrams=0
points=0
for m in range(1,8):
    for lam in parts(m,m):
        diagrams+=1
        boxes=[(i,j) for i,l in enumerate(lam) for j in range(l)]
        hooks=[1+sum((u==i and v>j) or (u>i and v==j) for u,v in boxes) for i,j in boxes]
        assert sum(hooks)==sum(1+i+j for i,j in boxes)
        t=tangent(boxes)
        assert all(a>0 for a in t.values()) and sum(t.values())==2*m
        assert Counter(x-y for (x,y),a in t.items() for _ in range(a) if x>y)==Counter(hooks)
        recovered={}
        for r in range(m+1,0,-1):
            dim=sum(a for (x,y),a in t.items() if (x-y)%r==0)
            recovered[r]=dim//2-sum(v for h,v in recovered.items() if h%r==0)
            assert dim%2==0 and recovered[r]==hooks.count(r)
        hgf=[1]+[0]*max_k
        for h in hooks:
            for j in range(h,max_k+1):
                hgf[j]+=hgf[j-h]
        counts=[0]*(max_k+1)
        for w in arrays(boxes,max_k,{}):
            points+=1
            counts[sum(w.values())]+=1
            sign_and_tangent(w)
        assert hgf==counts
        if lam in [(3,),(2,1)]:
            f=[1]+[0]*max_k
            for _ in [1,2]:
                for h in hooks:
                    for j in range(max_k,h-1,-1):
                        f[j]-=f[j-h]
            print(lam,'punctual',counts,'normalized handle',f)
print('Diagrams through size seven:',diagrams,'Lattices through defect eight:',points)
