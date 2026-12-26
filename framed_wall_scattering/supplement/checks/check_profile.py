"""Algebra and exponent tests for (192)-(238). Does not test analytic compactness."""
from itertools import product
from fractions import Fraction as Fr
from sympy import I, Matrix, diag, eye, kronecker_product as kron, sqrt, zeros

X = Matrix([[0, 1], [1, 0]])
Y = Matrix([[0, -I], [I, 0]])
Z = diag(1, -1)
J2 = Matrix([[0, -1], [1, 0]])
J = diag(J2, J2)


def column(v):
    return Matrix([v[k]-I*v[k+1] for k in range(0, 8, 2)])


def letter(T, positive=True):
    U = [t.conjugate() if positive else t for t in T]
    A = zeros(8, 2)
    B = zeros(8, 2)
    for i in range(8):
        z = column(eye(8)[:, i])
        A += kron(U[i], z)
        B += kron(U[i], J*z.conjugate())
    return A, B


def gram_data():
    v, w = 3*eye(8)[:, 0], 2*eye(8)[:, 4]
    y = Matrix([1, 2, 3, -4, 5, 6, 7, -2])
    g = (4*eye(2)+3*I*X)/5
    gram = []
    for positive in (True, False):
        for W in (w, 2*eye(8)[:, 2]):
            T = [(a*eye(2)+b*Z+c*Y)/sqrt(2) for a, b, c in zip(y, v, W)]
            A, B = letter(T, positive)
            if W != w:
                assert (A.H*B).expand() != zeros(2)
                continue
            G = sum((t*t for t in T), zeros(2))
            if positive:
                G = G.conjugate()
            gram.append(G.expand())
            assert (A.H*B).expand() == zeros(2)
            assert (A.H*A).expand() == (B.H*B).expand() == G.expand()
            assert A.row_join(B).rank() == 4
            U = g.conjugate() if positive else g
            Ap, Bp = letter([g*t*g.H for t in T], positive)
            for A0, A1 in [(A, Ap), (B, Bp)]:
                assert (kron(U, eye(4))*A0*U.H-A1).expand() == zeros(8, 2)
            for degree in (-2, -1, 0, 1, 2):
                # A_t = exp(-2ta) U_t, dilate by l=3. The multiplier is linear.
                scale = Fr(3)**(-2*degree)
                assert scale == 3*Fr(3)**(-2*(degree+1))*3
                assert scale != 3*Fr(3)**(-2*(degree+1))
    assert gram[0] == gram[1].conjugate() and gram[0] != gram[1]
    print("Two conjugate colour modules, orthogonal columns and colour covariance.")
    print("Off-diagonal Gram entries", *(A[0, 1] for A in gram))
    print("Nonzero-moment and incorrect-dilation controls rejected.")


def moving_column(v):
    z = Matrix([v[k]-I*v[k+1] for k in range(0, len(v), 2)])
    return z.row_join(diag(J2, J2, J2)*z.conjugate())


def rotations(v, axis):
    # Real coordinates of a+b i+c j+d k under left multiplication.
    ans = []
    for i in range(0, len(v), 4):
        a, b, c, d = v[i:i+4]
        ans.extend([(-b, a, -d, c), (-c, d, a, -b), (-d, -c, b, a)][axis])
    return Matrix(ans)


def normal_curvature():
    # Common rescaling of the three quaternionic directions is irrelevant.
    A = diag(*([1]*4+[sqrt(2)]*8))
    v = Matrix([3, -1, 2, 4, -1, 0, 3, 1, 8, -2, 3, -3])
    T = moving_column(A*v)
    C = (A*v).dot(A*v)
    assert (T.H*T).expand() == C*eye(2)
    P = eye(6)-T*T.H/C
    assert (P**2-P).expand() == zeros(6) and P.rank() == 4
    e = eye(12)
    # Compute normal curvature before the exterior power, using the projector.
    def mixed(a, b):
        m = moving_column(A*a)*moving_column(A*b).H
        return (P*(m-m.H)*P).applyfunc(lambda z: z.expand())
    tests = 0
    for i in range(12):
        assert mixed(v, e[:, i]) == zeros(6)
        for j in range(i):
            m = mixed(e[:, i], e[:, j])
            for k in range(3):
                assert mixed(rotations(e[:, i], k), rotations(e[:, j], k)) == m
                tests += 1
    # The two orders of the weighted chirality commutator in (212).
    assert [d*ch-ch*(d-4+6*(1-ch)) for d in (16,20) for ch in (1,-1)] == [4,8]*2
    print("Weighted moving column rank 2, complement rank 4 and exterior square rank 6.")
    print("Zero radial contraction in 12 directions and", tests, "curvature type identities.")


def exponents():
    eps = Fr(1,32)
    assert 1+2*eps < Fr(5-2,2)
    assert 4+2*eps < 5
    assert Fr(1,2)-eps == Fr(15,32)
    assert 10-2*4 == 2 and 8-2*4 == 0
    # Dirac derivative of the Laplace fundamental solution has power 1-d.
    for d in (2,5,8,9,12):
        exponent = 1-d+Fr(d,2)
        assert (abs(exponent)<=eps) == (d==2)
    # With a small angular parameter, V,U radial choices range independently.
    for T, U in product(range(1,65), repeat=2):
        if U > T:
            continue
        # Here exponents of L,T,U relative to R: L=1/4, U and T in [1/4,1].
        t, u = Fr(1,4)+Fr(3*T,256), Fr(1,4)+Fr(3*U,256)
        assert u-t <= 0 and u-1 <= 0 and u/2-t-Fr(1,4) < 0
        # Bound for the logarithmic factor after the discarded projection.
        assert (u-1)/2 + (t-u)*eps + Fr(1,4)-t <= -Fr(3,8)
    print("Power checks include the punctured flat two-plane with constant shell norm.")
    print("Five tangent derivatives suffice. Small-shell pairing margin", Fr(1,2)-eps)


if __name__ == "__main__":
    gram_data()
    normal_curvature()
    exponents()

