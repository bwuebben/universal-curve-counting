"""Translation tests and supplementary character checks. Run with sage -python.

Start with a framed cyclic quotient over the curve and the two-term model
of curve cohomology transverse to a smooth theta point. The comparisons of
obstruction theories and the passage to global cycles require proof outside
this script. No discriminant, theta equation or torus weight is inverted
in the deformation calculation.
"""

from sage.all import (
    QQ,
    LaurentPolynomialRing,
    Partitions,
    PolynomialRing,
    identity_matrix,
    matrix,
    vector,
    zero_matrix,
)


def endpoint(bound):
    """Euler characteristic of each monomial staircase in units of g-1."""
    count = 0
    for d in range(2, bound + 1):
        grades = {}
        for p in Partitions(d):
            cells = p.cells()
            j = -sum(1 + i + k for i, k in cells)
            grades.setdefault(j, []).append(list(p))
            count += 1
        minimum = -d * (d + 1) // 2
        assert min(grades) == minimum
        assert sorted(grades[minimum]) == [[1] * d, [d]]
        if d >= 3:
            assert len(grades) > 1  # these tie when the genus is one
    print(
        f"Staircases through d={bound}, d>=2: {count}. Only the two axes attain the minimum."
    )


def monic(d):
    """An explicit contraction of the framed plane tangent complex.

    In the basis 1,w,...,w^(d-1), w=x-a, the two arrows are a+W and b,
    where W is the companion matrix of p. Frame 1, coframe 0. A middle
    vector is (U,V,i,j). Check a polynomial change of basis with columns
    (gauge, tangent representatives, lifts of the moment equation).
    """
    ring = PolynomialRing(QQ, names=["a", "b"] + [f"c{i}" for i in range(2, d + 1)])
    a, b, *coefficients = ring.gens()
    c = [ring.one(), ring.zero()] + coefficients
    z = ring["z"].gen()
    p = sum(c[i] * z ** (d - i) for i in range(d + 1))
    unit = identity_matrix(ring, d)
    zero = zero_matrix(ring, d)
    e, null = unit.column(0), zero.column(0)
    W = matrix(ring, d, d)
    for k in range(d - 1):
        W[k + 1, k] = 1
    W.set_column(d - 1, [-c[d - k] for k in range(d)])
    X, Y = a * unit + W, b * unit
    assert X.charpoly("z") == p(z - a)
    assert X.trace() == d * a and Y.trace() == d * b
    # Unlike the scalar second coordinate, the extra slope y=b+r*w
    # permitted when M=L makes both bases cyclic for r!=0. Use the
    # translated graph p=w^d and retain the slope as an indeterminate.
    slope = ring["r"].gen()
    nilpotent = W.apply_map(lambda f: f.constant_coefficient())
    tilted = b * unit + slope * nilpotent
    assert tilted * nilpotent == nilpotent * tilted
    assert matrix([Y**j * e for j in range(d)]).det() == 0
    assert matrix([tilted**j * e for j in range(d)]).det() == slope ** (
        d * (d - 1) // 2
    )

    def pack(U, V, i, j):
        return vector(ring, U.list() + V.list() + list(i) + list(j))

    def gauge(A):
        return pack(A * X - X * A, A * Y - Y * A, A * e, null)

    def moment_lift(R):
        # Solve [W,V]+e*j=R from the last row up, with last row of V zero.
        V = matrix(ring, d, d)
        for k in reversed(range(1, d)):
            V.set_row(k - 1, R.row(k) + V.row(k) * W)
        j = R.row(0) + V.row(0) * W
        return pack(zero, V - V.trace() / d * unit, null, j)

    # A variation h of the last column changes p by -h. Its pairing
    # with a commuting variation k(W) of Y is tr(U_h k(W)).
    tangent_x, tangent_y = [], []
    powers = [W**i for i in range(d)]
    for i in range(1, d + 1):
        h = p.derivative() if i == 1 else z ** (d - i)
        U = matrix(ring, d, d)
        U.set_column(d - 1, [h[j] for j in range(d)])
        k = sum(c[j] * powers[i - 1 - j] for j in range(i))
        if i > 1:
            k -= (d - i + 1) * c[i - 1] / d * unit
        tangent_x.append(U)
        tangent_y.append(k)
        assert k * W == W * k
        assert U.trace() == k.trace() == (d if i == 1 else 0)
        assert (X + U).charpoly("z") == (p - h)(z - a)
        # Homogeneity for gluing in the line X. At the repeated graph
        # c_2=...=c_d=0 the centred Y basis reduces to the powers of w.
        for j, f in enumerate(k.column(0)):
            for exponents in f.dict():
                assert exponents[0] == exponents[1] == 0
                assert j + sum(l * n for l, n in enumerate(exponents)) == i - 1
        assert all(not f.constant_coefficient() for f in (k - powers[i - 1]).list())

    # The companion representative of translation differs from the
    # scalar representative by a change of cyclic basis. Use the latter
    # on the entire complex, including vectors off the moment kernel.
    translated = tangent_x[0]
    tangent_x[0] = unit

    def split(U, V, i, j):
        # Recover the gauge matrix from the frame and first d-1 columns.
        A = matrix(ring, d, d)
        A.set_column(0, i)
        centred = U - U.trace() / d * unit
        for k in range(d - 1):
            A.set_column(k + 1, centred.column(k) + W * A.column(k))
        R = U * Y - Y * U + X * V - V * X + e.column() * j.row()
        x = [(U * K).trace() for K in tangent_y]
        y = [(H * V).trace() for H in tangent_x]
        x[0], y[0] = x[0] / d, y[0] / d
        assert d * x[0] == U.trace() and d * y[0] == V.trace()
        return vector(ring, A.list() + x + y + R.list())

    elementary = []
    for k in range(d * d):
        A = matrix(ring, d, d)
        A[k // d, k % d] = 1
        elementary.append(A)
    columns = (
        [gauge(A) for A in elementary]
        + [pack(U, zero, null, null) for U in tangent_x]
        + [pack(zero, V, null, null) for V in tangent_y]
        + [moment_lift(R) for R in elementary]
    )
    inverse = (
        [split(A, zero, null, null) for A in elementary]
        + [split(zero, A, null, null) for A in elementary]
        + [split(zero, zero, v, null) for v in unit.columns()]
        + [split(zero, zero, null, v) for v in unit.columns()]
    )
    # Vectors are stored as rows, so both matrices are transposed.
    forward, backward = matrix(ring, columns), matrix(ring, inverse)
    assert (
        forward * backward == backward * forward == identity_matrix(ring, len(columns))
    )
    assert split(translated, zero, null, null)[
        d * d : d * d + 2 * d
    ] == identity_matrix(ring, 2 * d).row(0)
    assert split(zero, unit, null, null)[d * d : d * d + 2 * d] == identity_matrix(
        ring, 2 * d
    ).row(d)
    if d >= 3:
        assert powers[2].trace() == -2 * c[2] != 0
        assert (translated * powers[2]).trace() != 0
        assert translated[d - 3, d - 1] == (d - 2) * c[2] != 0
    return len(columns)


def theta_family():
    """Koszul equations s(a,b)=0 with s a transverse theta parameter."""
    ring = PolynomialRing(QQ, "s,a,b")
    s, a, b = ring.gens()
    equations = ring.ideal(s * a, s * b)
    assert equations == ring.ideal(s).intersection(ring.ideal(a, b))
    relation = matrix(ring, [[-b, a]])
    assert equations.syzygy_module() in (relation, -relation)
    # The image in degree -1 is s times this free syzygy, so H^-1 is
    # one line over s=0. On the punctured plane the Jacobian has rank one.
    jac = matrix(ring, [[f.derivative(v) for v in (s, a, b)] for f in equations.gens()])
    along = jac.apply_map(lambda f: f.subs({s: 0}))
    assert ring.ideal(along.list()) == ring.ideal(a, b)
    assert not any(along.minors(2)) and relation * along == 0
    assert jac.apply_map(lambda f: f.subs({s: 1, a: 0, b: 0})).rank() == 2
    assert jac.apply_map(lambda f: f.constant_coefficient()).rank() == 0

    # X,Y are the two spaces of sections, N the theta normal, X*Y*N=kappa.
    # The H^-1 generator has character (X*Y*N)^-1. Check in the ambient
    # bundle with the entire zero section and theta plane retained.
    chars = LaurentPolynomialRing(QQ, "X,Y,N")
    X, Y, N = chars.gens()
    kappa = N * X * Y
    zero = (1 - X**-1) * (1 - Y**-1)
    plane = 1 - N**-1
    koszul = (1 - (X * N) ** -1) * (1 - (Y * N) ** -1)
    assert koszul == N**-1 * zero + (1 - kappa**-1) * plane
    assert koszul != N**-1 * zero + plane  # omits the syzygy
    assert koszul != zero + (1 - kappa**-1) * plane  # omits intersection
    x, y, n = PolynomialRing(QQ, "x,y,n").gens()
    v = x + y + n
    assert (x + n) * (y + n) == x * y + n * v
    assert (x + n) * (y + n) != x * y + n * (x + y)
    print(
        "Theta equations (sa,sb): Jacobian ranks off theta / punctured plane / origin = 2/1/0."
    )
    print(
        "H^-1 has weight kappa^-1. Ambient Euler identities give theta excess v in Chow."
    )
    print("Controls omitting the syzygy, intersection or theta normal all fail.")


def polarization(bound):
    """Recover the signed Euler and response tests from the ordered P.

    X=tL, Y=(kappa/t)M. A monomial X^p Y^q has Euler characteristic
    b*(p+q-1) and first Chern character -(p-q)^2 theta after curve push.
    Use the unsimplified ordered polarization on both axes, so the second
    axis tests the cancellation of a determinant as well as its rank.
    """
    X, Y = LaurentPolynomialRing(QQ, "X,Y").gens()
    u, v = PolynomialRing(QQ, "u,v").gens()

    def partner(F):
        return X * Y * F(X**-1, Y**-1)

    def degrees(F):
        # Rank, determinant weights in X,Y (all in units of b), theta.
        return sum(
            m
            * vector(QQ, [p + q - 1, p * (p + q - 1), q * (p + q - 1), -((p - q) ** 2)])
            for (p, q), m in F.dict().items()
        )

    for d in range(2, bound + 1):
        a, D = d * (d - 1) // 2, d * (d + 1) // 2  # in units of b
        for axis in (X, Y):
            E = sum(axis**-j for j in range(d))
            P = E - (1 - X) * E * E(X**-1, Y**-1)
            expected = sum(axis**i for i in range(1, d + 1))
            assert P + partner(P) == expected + partner(expected)
            assert degrees(P) == degrees(expected) and degrees(P)[0] == a
            assert d - D + a == 0  # power of sigma
            if axis == Y:
                assert P != expected

            # H=e_T(kappa P^*)/e_T(P) after push on C. In the logarithm,
            # differentiate only the theta term at u=1,v=0. For a monomial
            # of weight w=p*u+q*(v-u), this term uses 1/w+1/(v-w).
            # On the second axis (d-1)(XY-1) has a zero-weight term.
            # It cancels against its Serre partner before Euler division.
            fixed = sum(m * X**p * Y**q for (p, q), m in P.dict().items() if p == q)
            assert fixed == (0 if axis == X else (d - 1) * (X * Y - 1))
            if axis == Y:
                assert fixed + partner(fixed) == 0
            response = 0
            for (p, q), m in (P - fixed).dict().items():
                w = p * u + q * (v - u)
                assert p != q
                term = (p - q) ** 2 * (1 / w + 1 / (v - w))
                assert term(u=1, v=0) == 0
                response -= m * term.derivative(v)(u=1, v=0)
            assert response == d

            # Restrict the excess class on the punctured theta plane to
            # the stabilizer of a nonzero x translation at a point. This
            # does not compute the virtual class relative to a fixed L.
            # The centred bundle V has multiplicities (i-1)*b.
            # Refined restriction of [Tot V] gives 1, while self-intersection
            # of the zero section gives e(V). These are distinct operations.
            for b in (1, 2, 3):
                sign = (-1) ** (b * D)
                weight = u if axis == X else v - u
                normal = obstruction = 1
                for i in range(2, d + 1):
                    normal *= (i * weight) ** (b * (i - 1))
                    obstruction *= (v - i * weight) ** (b * (i - 1))
                assert sign * obstruction(u=1, v=0) == (-1) ** (b * d) * normal(
                    u=1, v=0
                )
                assert (v * obstruction)(u=0, v=1) != 0
                if axis == X:
                    assert (v * normal)(u=0, v=1) == 0
                    assert (v * obstruction)(u=0, v=1) == 1
    print(
        f"At d=2..{bound}, ordered P matches the rank, determinant weights and theta class"
    )
    print("of the corresponding monic polarization on each axis.")
    print(
        "Each signed scalar is (-1)^(bd), with response / scalar = d including translations."
    )
    print("For b=1..3 at u=0,v=1, the first chart gives v e(kappa V*)=1 but v e(V)=0.")
    print(
        "Scope: finite chart and Euler checks, assuming curve duality and the smooth theta model."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    endpoint(14)
    sizes = [monic(d) for d in range(2, 8)]
    print("Polynomial inverse checks at d=2..7, middle dimensions", sizes)
    print("Two translations pair by d. The other d-1 pairs have identity matrix.")
    print("At d>=3, undeformed w^2 has trace -2*c2 and couples to x translation.")
    print(
        "When M=L a slope r gives second cyclic determinant r^(d(d-1)/2) on the repeated graph."
    )
    theta_family()
    polarization(8)
