"""Integral symplectic transvections, their invariant sublattices and framings."""
from itertools import combinations, product
from sage.all import ZZ, QQ, GF, matrix, identity_matrix, zero_matrix, binomial

def subsets(r):
    for k in range(r + 1):
        yield from combinations(range(r), k)

fields = [QQ] + [GF(p) for p in [2, 3, 5, 7]]
tested = 0
for genus in range(1, 7):
    n = 2*genus
    unit = identity_matrix(ZZ, n)
    form = zero_matrix(ZZ, n, n)
    loops = []
    for i in range(genus):
        form[2*i,2*i+1] = 1
        form[2*i+1,2*i] = -1
        loop = identity_matrix(ZZ, n)
        loop[2*i,2*i+1] += 1
        loops.append(loop)
    # Change coordinates to avoid a kernel test on already diagonal blocks.
    c = matrix(ZZ, n, n, lambda i,j: binomial(i,j))
    ci = c.inverse().change_ring(ZZ)
    form = ci.transpose()*form*ci
    loops = [c*t*ci for t in loops]
    assert all(t.transpose()*form*t == form for t in loops)
    assert all(s*t == t*s for s in loops for t in loops)
    for active in subsets(genus):
        diff = zero_matrix(ZZ, 0, n)
        for i in active:
            diff = diff.stack(loops[i]-unit)
        v = diff.right_kernel().basis_matrix()
        pairing = v*form*v.transpose()
        assert v.nrows() == n-len(active)
        assert list(pairing.elementary_divisors()) == [1]*(n-2*len(active))+[0]*len(active)
        for field in fields:
            vf = diff.change_ring(field).right_kernel().basis_matrix()
            pf = vf*form.change_ring(field)*vf.transpose()
            assert vf.nrows() == v.nrows()
            assert pf.nrows()-pf.rank() == len(active)
            tested += 1
print('Pinched surface forms, genera 1..6, rational and four prime fields:', tested)

# Independent multiplication and reduction in truncated augmentation rings.
cases = 0
for d in range(1, 4):
    for s in range(1, 6):
        powers = sorted([v for v in product(range(s), repeat=d) if sum(v)<s],key=sum)
        r = len(powers)
        def change(alpha,beta):
            v = tuple(a-b for a,b in zip(alpha,beta))
            if min(v)<0:
                return 0
            return 1 if sum(v)==0 else sum((i+1)*(a+1) for i,a in enumerate(v))
        m = matrix(ZZ, r, r, lambda i,j: change(powers[i],powers[j]))
        assert m.det()==1
        if s>1:
            assert m[:prev.nrows(),:prev.ncols()]==prev
        prev=m
        for i in range(d):
            x = matrix(ZZ, r, r, lambda j,k: int(all(
                a-b == int(h==i) for h,(a,b) in enumerate(zip(powers[j],powers[k])))))
            assert x**s==0 and m*x==x*m
            cases+=1
print('Generator changes commute with augmentation variables:',cases)
