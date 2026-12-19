"""Exact checks for Theorem 3.1. No packages. Distinguish canonical and point marks.

Compute connected coefficients directly from products of labelled diagonals,
then compare with a power series reversion using rational coefficients.
"""
from fractions import Fraction as Q
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import factorial

M = 8
zero = [Q(0)] * (M+1)
one = zero.copy()
one[0] = Q(1)
t = zero.copy()
t[1] = Q(1)


def mul(p,q):
    return [sum(p[j]*q[i-j] for j in range(i+1)) for i in range(M+1)]


def compose(p,q):
    assert not q[0]
    value = zero.copy()
    for a in reversed(p):
        value = mul(value,q)
        value[0] += a
    return value


def exp(p):
    assert not p[0]
    value = one.copy()
    for i in range(1,M+1):
        value[i] = sum(k*p[k]*value[i-k] for k in range(1,i+1))/i
    return value


def rhs(a,l):
    # H=t exp(l(H)), W=H*l'(H), log(Q)=log(1-W)-a(H).
    H = t
    for _ in range(M):
        H = mul(t,exp(compose(l,H)))
    W = compose([j*v for j,v in enumerate(l)], H)
    log1 = compose([Q(0)]+[Q(-1,j) for j in range(1,M+1)], W)
    return H, [(x-y)/2 for x,y in zip(log1, compose(a,H))]


@lru_cache(None)
def join(state, subset, decoration):
    # Each label is a bit. Component decorations are 0, 1 (K), 2 (point).
    touched = [(b,d) for b,d in state if b & subset]
    excess = subset.bit_count() - len(touched)
    if excess + bool(decoration) + sum(bool(d) for b,d in touched) > 1:
        return None
    merged = sum(b for b,d in touched)
    mark = decoration or excess or sum(d for b,d in touched)
    new_state = [(b,d) for b,d in state if not (b & subset)] + [(merged,mark)]
    return tuple(sorted(new_state)), (-1)**excess


def lhs(n,a,l):
    factors = []
    for r in range(1,n+1):
        for group in combinations(range(n),r):
            mask = sum(1<<j for j in group)
            if r == 1:
                factors.append((mask,2,Q(1)))
            elif r % 2 == 0:
                factors.append((mask,1,-factorial(r)*(a[r]+r*l[r])/2))
            else:
                factors.append((mask,0,factorial(r-1)*l[r-1]))
    terms = {tuple((1<<j,0) for j in range(n)):Q(1)}
    result = [Q(0)]*3
    for k in range(n+1):
        nxt = defaultdict(Q)
        for state,v in terms.items():
            if len(state)==1:
                result[state[0][1]] += v/factorial(n)
            for mask,dec,c in factors:
                step = join(state,mask,dec)
                if step:
                    new_state,sign = step
                    nxt[new_state] += sign*c*v/(k+1)
        terms = nxt
        if not terms:
            break
    join.cache_clear()
    return result


if __name__ == '__main__':
    for case in (1,2):
        a,l=zero.copy(),zero.copy()
        for j in range(2,M+1,2):
            a[j]=Q((-1)**(j//2)*(j+case),j+3)
            l[j]=Q(j*case-4,2*j+1)
        H,K = rhs(a,l)
        for n in range(1,M+1):
            actual = lhs(n,a,l)
            expected = [H[n]/n,K[n],H[n]]
            assert actual == expected,(case,n,actual,expected)
            print('case',case,'labels',n,'curve, canonical, marked:', *(str(x) for x in actual))
