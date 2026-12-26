"""Raise directly in the cyclic chart, with all cotangent slots.
Integers mask 1,2,4,8 denote da,dz,dh,dc. The two last powers must be negative.
No reduction by a Lie algebra relation is used.
"""
from fractions import Fraction as Q
from collections import defaultdict
from math import factorial, comb
from itertools import product

# Each entry is (scalar coefficient, exponents of a,z,h,c).
field = [
    [(2,(1,0,1,0)), (3,(0,1,0,1))],
    [(3,(0,1,1,0)), (Q(2,3),(2,0,0,1))],
    [(-1,(0,0,2,0)), (-Q(2,3),(1,0,0,2))],
    [(-3,(0,0,1,1))],
]

def act(u):
    out = defaultdict(Q)
    for (ex, slots), value in u.items():
        for i, terms in enumerate(field):
            for factor, powers in terms:
                for j in range(4):
                    e = tuple(ex[b] + powers[b] - (j == b) for b in range(4))
                    if max(e[2:]) >= 0:
                        continue
                    if i == j:
                        out[e,slots] += value * factor * ex[i]
                    if not powers[j]:
                        continue
                    for k, form in enumerate(slots):
                        if not form & (1<<i):
                            continue
                        rest = form ^ (1<<i)
                        if rest & (1<<j):
                            continue
                        sign = (-1)**sum(bool(rest & (1<<l))
                                         for l in range(min(i,j)+1,max(i,j)))
                        target = slots[:k] + (rest | (1<<j),) + slots[k+1:]
                        out[e,target] += sign * value * factor * powers[j]
    return {k:v for k,v in out.items() if v}

def raise_c(g,power,steps,wedge=False):
    slots = ((13,) if wedge else ()) + (12,)*(g-int(wedge))
    u = {((0,0,-1,-1-power),slots): Q((-1)**power*factorial(power))}
    for _ in range(steps):
        u = act(u)
    return u

def weights(g):
    # Omit slope derivatives. Compute spatial multiplicities by subtraction.
    from collections import Counter
    for cost in range(2*g):
        w = Counter()
        for a,z,c,p,r in product(range(cost+1),repeat=5):
            if 2*a+3*z+c+p+2*r != cost:
                continue
            w[5*(g-1)-2*a-3*z-3*c-2*p-3*r] += comb(2*g,p)*comb(2*g,r)
        mult={j:w[j]-w[-j-2] for j in range(5*(g-1)+1) if w[j]!=w[-j-2]}
        assert all(v>0 for v in mult.values())
        yield cost-3*(g-1),mult,sum((j+1)*v for j,v in mult.items())

if __name__ == "__main__":
    for g,h,s,p,e,mask,expected in [(2,3,3,False,(0,1,-1,-1),(12,12),216),
                           (2,2,2,True,(1,0,-1,-1),(13,12),4),
                           (3,5,4,False,(2,0,-1,-2),(12,)*3,2880)]:
        value = raise_c(g,h,s,p)[e,mask]
        assert value == expected
        print(g,h,s,p,value)
    u = raise_c(3,5,3)
    assert u[(2,0,-2,-2),(12,)*3] == 960
    assert u[(0,1,-1,-3),(12,)*3] == 2*2880
    assert u[(1,0,-1,-2),(9,12,12)] == -160
    assert u[(0,0,-1,-2),(6,12,12)] == -1440
    assert [v for _,_,v in weights(2)] == [6,19,32,11]
    assert list(weights(3))[-1][-1] == 966
    print(list(weights(2)))
    for g in range(2,9):
        print(g,list(weights(g))[-1][2])
