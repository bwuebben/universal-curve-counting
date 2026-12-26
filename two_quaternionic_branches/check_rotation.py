"""Full 64-dimensional spin test of (1.2), (2.1) and (2.4).

No quaternion matrix or form representation is imported from the other test.
All matrix entries are small Gaussian integers represented exactly with
complex128. Every comparison is entrywise, without a tolerance.
"""
from functools import reduce
from itertools import product
import numpy as np

# Signed basis indices 1,i,j,k.  The product is determined by orientation.
B = range(1, 5)


def mul(a, b):
    if a < 0:
        return -mul(-a, b)
    if b < 0:
        return -mul(a, -b)
    if a == 1 or b == 1:
        return a*b
    if a == b:
        return -1
    return (9-a-b) * (1 if (b-a) % 3 == 1 else -1)


X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
G = [reduce(np.kron, [Z]*j + [p] + [np.eye(2)]*(5-j))
     for j in range(6) for p in (X, Y)]
unit = np.eye(64)
zero = np.zeros_like(unit, dtype=complex)


def equal(a, b):
    assert np.array_equal(a, b)


def anti(a, b):
    return a @ b + b @ a


for j, k in product(range(12), repeat=2):
    equal(G[j].conj().T, G[j])
    equal(anti(G[j], G[k]), 2*int(j == k)*unit)


def gamma(group, a):
    return (1 if a > 0 else -1)*G[4*group+abs(a)-1]


# Kinetic symbol and coefficient of x_j y_k in the mass.
def kinetic(b):
    return ([gamma(0, mul(j, b)) for j in B] +
            [gamma(1, mul(b, j)) for j in B])


def mass(b, j, k):
    return gamma(2, mul(mul(j, b), k))


def yukawa(b, c, j, xterm):
    # Coefficient of x_j or y_j from differentiating the mass of D_c with D_b.
    A = kinetic(b)
    return sum(A[k+3] @ mass(c, j, k) if xterm
               else A[k-1] @ mass(c, k, j) for k in B)


for b, c, j, xterm in product(B, B, B, [False, True]):
    equal(yukawa(b, c, j, xterm) + yukawa(c, b, j, xterm),
          2*int(b == c)*yukawa(1, 1, j, xterm))
for b, c in product(B, repeat=2):
    A, D = kinetic(b), kinetic(c)
    for j, k in product(range(8), repeat=2):
        equal(anti(A[j], D[k]) + anti(A[k], D[j]),
              4*int(b == c and j == k)*unit)
print("64 spin components: Clifford relations and all polarized kinetic and Yukawa terms OK")


def insertion(b, s):
    # Four times the coefficient of each real coordinate in V_{b,s}.
    return ([2*gamma(0, mul(mul(j, s), b)) for j in B] +
            [-gamma(1, mul(mul(s, b), j)) for j in B])


for s in (2, 3, 4):
    A = [kinetic(b) for b in B]
    V = [insertion(b, s) for b in B]
    for j, k in product(range(8), repeat=2):
        # Coefficient of coordinate j times momentum k.
        xs = mul(j+1, s) if j < 4 else 0
        orbital = int(xs == k+1)-int(xs == -(k+1))
        equal(sum(anti(a[k], v[j]) for a, v in zip(A, V)), 16*orbital*unit)
    spin = sum(gamma(1, mul(s, j)) @ gamma(1, j) for j in B)
    # Coefficient left after the derivative acts on the insertion, omitting -i.
    pieces = [sum(a[j] @ v[j] for a, v in zip(A, V)) for j in range(8)]
    equal(sum(pieces), 4*spin)
    equal(sum(pieces[:4]), zero)
    assert np.any(sum(pieces[:4])-sum(pieces[4:]) != 4*spin)  # wrong relative sign
    for b in B:
        for j, k, v in product(B, B, insertion(b, s)):
            equal(anti(mass(b, j, k), v), zero)
print("Three rotations: orbital, spin and mass coefficients OK. Reversed insertion sign rejected.")
