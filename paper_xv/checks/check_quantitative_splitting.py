"""Exact algebra for the comparison of area bounds. Run with Python and SymPy."""

from sympy import Matrix, diag, expand, eye, simplify, symbols, zeros


def intersections():
    # Coefficients in the basis (xi, fibre) for the bundle of lines.
    b = symbols("b", integer=True, positive=True)
    intersection = Matrix([[-2 * b, 1], [1, 0]])

    def product(left, right):
        return expand(left.dot(intersection * right))

    xi = Matrix([1, 0])
    canonical = -2 * xi
    quintic = Matrix([5, 5 * b + b + 2])
    degree = product(-xi, quintic)
    genus = expand(1 + product(quintic, quintic + canonical) / 2)
    assert degree == 4 * b - 2
    assert genus == 9 * b + 9
    assert expand(9 * degree - genus) == 27 * (b - 1)

    quadratic = Matrix([2, 3 * b])
    assert product(-xi, quadratic) == b
    for d in (1, 2):
        k = symbols("k")
        curve = Matrix([d, 2 * d * b - k])
        upper = expand(1 + product(curve, curve + canonical) / 2)
        assert upper == 1 + b * d**2 - (d - 1) * k
        assert simplify((4 * k - upper).subs(k, d * b / 2)) == b - 1
    print("Adjunction, tautological degrees and root bounds verified for symbolic b.")


def matrices():
    t, x, y, z, a, d, beta, c = symbols("t x y z a d beta c")
    change = diag(1, t)
    linear = Matrix([[a, beta], [t * c, d]])
    assert change.inv() * linear * change == Matrix([[a, t * beta], [c, d]])
    u = Matrix([[0, 1], [t, 0]])
    q = diag(-(t**2), t)
    assert u.T * q + q * u == zeros(2)
    assert q.det() == -(t**3)
    assert q * change == t**2 * diag(-1, 1)
    # The isotropic field (1, r) at t=r^2 sees the cubic order exactly.
    r = symbols("r", real=True)
    field = Matrix([1, r])
    row = q.subs(t, r**2) * field
    assert field.dot(row) == 0
    assert simplify(row.dot(row) / field.dot(field)) == r**6
    omega = Matrix([[0, 1], [-1, 0]])
    s = Matrix([[x, y], [z, -x]])
    pairing = s.T * omega
    assert pairing == pairing.T
    assert (s * s + s.det() * eye(2)).expand() == zeros(2)
    assert (s.T * pairing + s.det() * omega).expand() == zeros(2)
    print("Rescaling, spin model, isotropic quotient and determinant identity verified.")


if __name__ == "__main__":
    intersections()
    matrices()
