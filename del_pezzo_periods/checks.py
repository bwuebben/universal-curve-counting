"""Arithmetic checks for the del Pezzo paper. Python 3, standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, prod


def add(*v):
    return tuple(map(sum, zip(*v)))


def mul(k, v):
    return tuple(k * x for x in v)


def dot(u, v):
    return u[0]*v[0] - sum(a*b for a, b in zip(u[1:], v[1:]))


A = (0, 0, 0, 0)
H = (1, 0, 0, 0)
E = [(0,) + tuple(int(i == j) for j in range(3)) for i in range(3)]
B = [add(H, mul(-1, e)) for e in E]
K = add(mul(2, H), mul(-1, add(*E)))  # H prime
D = add(H, K)
R = add(K, mul(-1, H))
lower = [A, *B, H, K]
upper = [mul(-1, x) for x in [A, *B, K, H]]
sign = [1, -1, -1, -1, 1, 1]


def chi(u, v):
    x = add(v, mul(-1, u))
    return 1 + F(dot(x, x) + dot(x, D), 2)


for i, j in product(range(6), repeat=2):
    assert chi(lower[i], upper[j]) == sign[i] * (i == j)
    if i > j:
        assert chi(lower[i], lower[j]) == chi(upper[j], upper[i]) == 0
for sequence in [lower, upper]:
    assert sum(sign) == 0
    assert add(*(mul(s, x) for s, x in zip(sign, sequence))) == A
    assert sum(s*dot(x, x) for s, x in zip(sign, sequence)) == 2
assert [dot(D, x) for x in lower] == [0, 2, 2, 2, 3, 3]
assert [dot(R, x) for x in lower] == [0, 0, 0, 0, 1, -1]
for C in [H, K]:
    lines = [add(C, mul(-1, b)) for b in B]
    for i, j in product(range(3), repeat=2):
        assert dot(lines[i], lines[j]) == -(i == j)
        assert dot(C, lines[i]) == 0
        assert dot(D, lines[i]) == 1
print("Both Euler bases, point signs, degrees, root intersections and line loci agree.")

# Coordinates a+b*w, w^2+w+1=0. Verify critical values and angular Hessians.
one = (1, 0)
w = (0, 1)
wb = (-1, -1)
def times(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c-b*d


def conj(x):
    return x[0]-x[1], -x[1]


for z, value, det in [(one, 6, 12), (w, -3, 3), (wb, -3, 3), ((-1, 0), -2, -4)]:
    xyz = (z, z, conj(times(z, z)))
    diffs = [add(x, mul(-1, conj(x))) for x in xyz]
    assert len(set(diffs)) == 1
    a, b, c = (add(x, conj(x))[0] for x in xyz)
    assert a+b+c == value and (a+c)*(b+c)-c*c == det
    if value == -3:
        # R evaluation in units i sqrt(3), then multiply by -1/sqrt(3).
        assert diffs[0] in [(1, 2), (-1, -2)]
        assert -diffs[0][0] == dot(R, K if z == w else H)
print("Critical values, angular Hessians and the order at the minima agree.")

# Compare the two independent ways to obtain the log coefficients.
# Constant term by a walk on the lattice. For d=aH-sum b_i E_i with all
# intersections nonnegative, order the six counts as (a-b_j-b_k; b_i).
rays = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]
N = 24
coeff = Counter()
for a in range(N+1):  # 2 sum b_i <= 3a, so n >= 3a/2
    for b in product(range(a+1), repeat=3):
        n = 3*a-sum(b)
        if not 1 <= n <= N:
            continue
        m = tuple(a-sum(b)+x for x in b) + b
        if min(m) >= 0:
            coeff[n] += F((-1)**(n-1)*factorial(n-1)*(-1)**sum(m),
                          prod(map(factorial, m)))
walk = Counter({(0, 0): 1})
for n in range(1, N+1):
    forward = Counter()
    for (i, j), v in walk.items():
        for x, y in rays:
            forward[i+x, j+y] += v
    walk = forward
    assert coeff[n] == -F(walk[0, 0], n)
assert [coeff[k] for k in range(1, 5)] == [0, -3, -4, F(-45, 2)]
print("Line coefficients equal minus the torus moments divided by n for n=1,...,24.")

# F has r final factors and m pencils. Double the imaginary coefficient.
possible = [(m, r) for m in range(4) for r in (1, 2) if r == 2 or m <= 1]
assert [(m, r) for m, r in possible if 2*m-3*r >= 0] == [(3, 2)]
print("Only the kernel can have nonnegative imaginary part on the wall.")
