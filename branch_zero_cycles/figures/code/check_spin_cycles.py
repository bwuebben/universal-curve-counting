"""Expand actual log-density products by labelled intersections before integration."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod

if not __debug__:
    raise SystemExit("Assertions required")

M = 12


def logarithm(series):
    # Formal derivative divided by the unit, integrated back.
    out = [Q(0)]
    for i in range(1, len(series)):
        out.append(series[i]-sum((j*out[j]*series[i-j] for j in range(1, i)), Q(0))/i)
    return out


sinhc = [Q(1, 4**j*factorial(2*j+1)) for j in range(M//2+1)]
cosh = [Q(1, 4**j*factorial(2*j)) for j in range(M//2+1)]
A = [-c for c in logarithm(sinhc)]
C = logarithm(cosh)


def log_terms(size, virtual):
    for r in range(1, size//2+1):
        d = 2*r
        tangent = (-4)**r*A[r] if virtual else A[r]+C[r]
        normal = (-1)**r*C[r] if virtual else 0
        yield d+1, 0, factorial(d)*(tangent+normal)
        yield d, 1, -factorial(d)*((d+1)*tangent+d*normal)/2


@lru_cache(None)
def choices(state):
    # Blocks remember size and whether decorated by c_1(K_C).
    table = defaultdict(Counter)
    for counts in product(*(range(k+1) for k, _ in state)):
        arity = sum(counts)
        if arity < 2:
            continue
        hit = [b for b, j in zip(state, counts) if j]
        untouched = [b for b, j in zip(state, counts) if not j]
        loops = arity-len(hit)
        ways = (-1)**loops*prod(comb(k, j) for (k, _), j in zip(state, counts))
        for mark in [0, 1]:
            power = mark+loops+sum(e for _, e in hit)
            if power > 1:
                continue
            new = tuple(sorted(untouched+[(sum(k for k, _ in hit), power)]))
            table[arity, mark][new] += ways
    return table


def expand(size, virtual):
    # Each multiplication applies one actual log term, with full label count.
    current = {((1, 0),)*size: Q(1)}
    final = defaultdict(Q)
    terms = list(log_terms(size, virtual))
    for round_number in range(1, size//2+1):
        nxt = defaultdict(Q)
        for state, weight in current.items():
            possible = choices(state)
            for k, mark, coefficient in terms:
                for new, mult in possible.get((k, mark), {}).items():
                    value = weight*coefficient*mult/round_number
                    if all(e for _, e in new):
                        final[tuple(t for t, _ in new)] += value
                    else:
                        nxt[new] += value
        current = nxt
    return {k: v for k, v in final.items() if v}


def partitions(total, start=2):
    if total == 0:
        yield ()
    for i in range(start, total+1, 2):
        for rest in partitions(total-i, i):
            yield (i,)+rest


def predicted(p):
    ways = factorial(sum(p))//prod(factorial(k) for k in p)
    ways //= prod(factorial(j) for j in Counter(p).values())
    return ways*prod(-Q(factorial(k-1), 2**k) for k in p)


for m in range(2, M+1, 2):
    sig = expand(m, False)
    virt = expand(m, True)
    assert all(type(x) is Q for x in [*sig.values(), *virt.values()])
    assert sig == virt == {p: predicted(p) for p in partitions(m)}, (sig, virt)
    for b in range(1, 15):
        # This step alone takes degrees. The preceding comparisons keep all
        # coefficients of the distinct decorated small-diagonal types.
        degree = sum(weight*(2*b)**len(p) for p, weight in sig.items())/factorial(m)
        assert degree == (-1)**(m//2)*Q(comb(b, m//2), 2**m)
    print("m =", m, "block types =", len(sig), "one block =", sig[(m,)])
print("ordered signature, normalized virtual and spin-divisor predictions agree")


def mul(f, g):
    return [sum(f[j]*g[i-j] for j in range(i+1)) for i in range(M+1)]


def exp(f):
    result = [Q(1)]
    for n in range(1, M+1):
        result.append(sum(k*f[k]*result[n-k] for k in range(1, n+1))/n)
    return result


# The point-decorated odd connected logarithm is determined up to sign
# by h(t) = 2 i arcsin(t/2). First work in u = i*t, using 2 asinh(u/2).
h = [Q(0)]*(M+1)
for j in range((M+1)//2):
    h[2*j+1] = Q((-1)**j*comb(2*j, j), 16**j*(2*j+1))
identity = [Q(1)]+[Q(0)]*M
one = identity.copy()
one[2] = -Q(1, 2)
u, v = identity, one
for a in range(14):
    out = exp([a*x for x in h])
    assert [x*(-1)**(i//2) if i % 2 == 0 else Q(0) for i, x in enumerate(out)] == u
    u, v = v, [2*x-y for x, y in zip(mul(one, v), u)]
print("one-point Chebyshev control through degree 12 passed")
