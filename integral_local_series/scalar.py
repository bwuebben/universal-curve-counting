"""Exact scalar obstructions. Run with sage -python scalar.py."""
from sage.all import (QQ, ZZ, PolynomialRing, NumberField, Partitions, matrix,
                      vector, diagonal_matrix, prod, GF, block_matrix)


def scalar(n, prime, b_values):
    T = PolynomialRing(QQ, "T").gen()
    f = T**3-T-1 if prime == 3 else T**2+T+2
    assert f.change_ring(GF(prime)).is_irreducible()
    assert all((T**j-1).change_ring(GF(prime)).gcd(f.change_ring(GF(prime))).degree() == 0
               for j in range(1, n+1))
    K = NumberField(f, "y")
    y = K.gen()
    parts = [tuple(mu) for mu in Partitions(n)]
    d = len(parts)
    z = [mu.aut() for mu in Partitions(n)]
    h = [(-1)**len(mu)*zz for mu, zz in zip(parts, z)]
    unit = vector(K, [int(len(mu) == n) for mu in parts])
    D = matrix(K, d, d)
    r = lambda k: (y**k+1)/(y**k-1)
    for j, mu in enumerate(parts):
        D[j, j] = sum(k*k*r(k) for k in mu)-n*r(1)
        # Split a part. The reverse entries follow by self-adjointness.
        for pos, k in enumerate(mu):
            for a in range(1, k):
                m = mu[:pos]+mu[pos+1:]+(a, k-a)
                i = parts.index(tuple(sorted(m, reverse=True)))
                D[i, j] += QQ(k)*z[i]/(2*z[j])
    for i, mu in enumerate(parts):
        for j, nu in enumerate(parts):
            if len(mu) == len(nu)+1:
                D[j, i] = D[i, j]*h[j]/h[i]
    H = diagonal_matrix(K, h)
    assert D*H == H*D.transpose()

    def orbit(v):
        cols = [v]
        for _ in range(1, d):
            cols.append(D*cols[-1])
        return matrix(K, cols).transpose()

    # Solve the same systems over the rationals in the power basis of K.
    def inverse(M):
        r = K.degree()
        B = block_matrix(QQ, [[a.matrix().transpose() for a in row] for row in M])
        C = B.inverse()
        return matrix(K, d, d, lambda i,j: K(list(C.column(r*j)[r*i:r*i+r])))

    B = orbit(unit)
    inv = inverse(B)
    assert B*inv == 1
    T = matrix.identity(K, d)
    tr = []
    for _ in range(d):
        tr.append(T.trace())
        T = T*D
    tau = vector(K, tr)*inv
    euler = H*tau
    cap = vector(K, [(-1)**n/prod(1-y**(-j) for j in mu) for mu in parts])
    C = orbit(cap)
    Ci = inverse(C)
    assert C*Ci == 1
    # Multiplication by the cap is C B^(-1).
    v = y**n * (B*(Ci*(B*(Ci*euler))))
    for b in b_values:
        power = v
        if b > 1:
            L = orbit(v)*inv
            power = L**(b-1)*v
        value = tau.dot_product(power)
        den = max(-c.valuation(prime) for c in value.list() if c)
        residue = [ZZ(GF(prime)(c*prime**den)) for c in value.list()]
        print("g =", b+1, "n =", n, "rank =", d, "power =", den, "residue =", residue, flush=True)
        assert (den, residue) == expected[(n, b+1)]


expected = {
    (5, 4): (2, [0, 3]),
    (5, 6): (4, [4, 3]),
    (5, 10): (11, [0, 4]),
    (9, 2): (1, [0, 2, 1]),
}


if __name__ == "__main__":
    scalar(5, 5, [3, 5, 9])
    scalar(9, 3, [1])
