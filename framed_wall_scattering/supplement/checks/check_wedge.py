"""Exact Euclidean Clifford algebra and letter tests for the two scalar boundaries."""
from fractions import Fraction as F
from itertools import product
from functools import reduce
from collections import defaultdict


def combine(*pieces):
    result = defaultdict(F)
    for piece in pieces:
        for a, x in piece.items():
            result[a] += x
    return {a: x for a, x in result.items() if x}


def scale(c, piece):
    return {a: c*x for a, x in piece.items() if c*x}


def mult(left, right):
    result = defaultdict(F)
    for a, x in left.items():
        for b, y in right.items():
            exchanges = sum((b & ((1 << i)-1)).bit_count()
                            for i in range(a.bit_length()) if a >> i & 1)
            result[a ^ b] += x*y*(-1)**exchanges
    return combine(result)


def word(*factors):
    return reduce(mult, factors, {0: F(1)})


identity = word()
c = [{1 << i: F(1)} for i in range(9)]
for sign_2, sign_d in product([1, -1], repeat=2):
    second = scale(sign_2, word(*c[4:8]))
    diff = scale(F(sign_d, 4), word(*(combine(c[i], scale(-1, c[i+4]))
                                    for i in range(4))))
    for op in second, diff:
        assert mult(op, op) == identity
        assert word(op, c[8], op) == c[8]
        projector = scale(F(1, 2), combine(identity, op))
        for i in range(4):
            normal = c[i+4] if op == second else combine(c[i], scale(-1, c[i+4]))
            assert not word(projector, normal, projector)
            for j in (i, i+4):
                target = scale(-1 if j >= 4 else 1, c[j]) if op == second else c[j ^ 4]
                assert word(op, c[j], op) == target
    assert word(*([second, diff]*4)) == identity
    assert len({tuple(sorted(op.items())) for k in range(4)
                for op in (word(*([second, diff]*k)),
                           word(second, *([diff, second]*k)))}) == 8
print("All four pairs of boundary signs give the eight reflections and rotations.")
print("The tangential Clifford commutes. The signed mass transforms like the momentum.")


# Normalized inner products of b^i c^j theta_S have squared norm i! j!.
# Test in an unnormalized basis so that all matrices are integral.
from math import factorial
import sympy as sp

for g in (2, 3):
    dim = 2*g
    basis = [(i, j, S) for i in range(3) for j in range(3)
             for S in range(1 << dim) if i+j+S.bit_count() == 2]
    metric = sp.diag(*(factorial(i)*factorial(j) for i, j, S in basis))
    J = sp.diag(*([sp.Matrix([[0, -1], [1, 0]])]*g))
    def sign(S, k):
        return (-1)**((S & ((1 << k)-1)).bit_count())

    def derivative(k):
        out = sp.zeros(len(basis))
        for idx, (i, j, S) in enumerate(basis):
            if i and not S >> k & 1:
                out[basis.index((i-1, j, S | (1 << k))), idx] += i*sign(S, k)
            p = k ^ 1
            if S >> p & 1:
                out[basis.index((i, j+1, S ^ (1 << p))), idx] += J[p, k]*sign(S, p)
        return out

    def exterior(i, j):
        out = sp.zeros(len(basis))
        for idx, (b, d, S) in enumerate(basis):
            if not S >> j & 1:
                continue
            rem = S ^ (1 << j)
            if not rem >> i & 1:
                out[basis.index((b, d, rem | (1 << i))), idx] = sign(S, j)*sign(rem, i)
        return out

    ops = [derivative(i) for i in range(dim)]
    adj = [metric.inv()*M.T*metric for M in ops]
    num = sp.diag(*(i+j for i,j,S in basis))
    for i, j in product(range(dim), repeat=2):
        assert (ops[i]*ops[j]+ops[j]*ops[i]).is_zero_matrix
        rhs = (num if i == j else sp.zeros(len(basis)))
        rhs += exterior(i,j) + J[j^1,j]*J[i^1,i]*exterior(j^1,i^1)
        assert ops[i]*adj[j]+adj[j]*ops[i] == rhs
    if g == 3:
        assert [sum((S >> 4).bit_count()==n for _, _, S in basis)
                for n in range(3)] == [17,12,1]
    print(g, "quaternions,", len(basis), "states,", dim**2, "ordered pairs passed.")
