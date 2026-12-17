"""Symbolic controls for the area, angle and double-cover arguments."""

from itertools import product
from sympy import I, Matrix, Poly, Rational, diag, expand, eye, factor, simplify, sqrt, symbols, zeros


def check_rotation():
    x, y = symbols("x y", real=True)
    a = diag(I, -I)
    f = Matrix([[0, 1], [-1, 0]])
    h = x*a+y*f
    assert h.H == -h and h.trace() == 0
    assert (h*h+(x*x+y*y)*eye(2)).expand() == zeros(2)
    # Simultaneous eigenvectors would lie in the kernel of the commutator.
    assert (a*f-f*a).det() == 4
    print("Rotation generator, scalar square and invertible commutator verified.")


def check_angles():
    a, b, t = symbols("a b t", positive=True)
    x = symbols("x", real=True)
    numerator = a*x+b*(1-x)
    denominator2 = a**2*x+b**2*(1-x)
    # The polar map has the asserted minimum, including equal singular values.
    assert factor((a+b)**2*numerator**2-4*a*b*denominator2
                  -(a-b)**2*(a*x+b*x-b)**2) == 0
    h = diag(a, b)
    roots = Matrix([[sqrt(b), sqrt(b)], [I*sqrt(a), -I*sqrt(a)]])
    assert (roots.T*h*roots).expand() == Matrix([[0, 2*a*b], [2*a*b, 0]])
    assert simplify(roots.det() * roots.det().conjugate()) == 4*a*b
    slopes = Matrix([[1, 1], [sqrt(t), -sqrt(t)]])
    q = diag(-t**2, t)
    assert (slopes.T*q*slopes).expand() == Matrix([[0, -2*t**2], [-2*t**2, 0]])
    assert simplify(slopes.det()**2/(1+t)**2 - 4*t/(1+t)**2) == 0
    # Check cancellation of all off-diagonal terms against two opposite phases.
    u, v, w, z = symbols("u v w z")
    matrix = Matrix([[u, v], [w, z]])
    tests = [Matrix([sqrt(b), sign*sqrt(a)])/sqrt(a+b) for sign in (-1, 1)]
    average = sum(((h*y).T*matrix*y)[0] for y in tests)/2
    assert simplify(average - a*b*(u+z)/(a+b)) == 0
    print("Polar minimum, opposite phases, isotropic angle and spin slopes verified.")


def check_genus_two():
    # The affine canonical coordinates are dx/y and x dx/y on y^2=x^6-1.
    x = symbols("x")
    p = Poly(x**6-1, x)
    assert p.gcd(p.diff()).degree() == 0
    roots = [1, -1] + [(s+e*I*sqrt(3))/2 for s, e in product((-1, 1), repeat=2)]
    assert len(set(roots)) == 6
    for r in roots:
        assert expand(p.as_expr().subs(x, r)) == 0
        assert (Matrix([[1, r]])*Matrix([-r, 1]))[0] == 0
    assert p.eval(2) != 0
    print("Genus two: six distinct evaluation directions, [1:2] outside.")


def check_quartic():
    # For z=a*x+b*y with ab nonzero compare the coefficients of
    # (P*x^2+Q*x*y+R*y^2)^2. P^2=1+a^4, PQ=2a^3b, R/P=b^2/a^2.
    a, b, x, y = symbols("a b x y")
    p2 = 1+a**4
    r2 = p2*b**4/a**4
    q2 = 4*a**6*b**2/p2
    assert simplify((r2-1-b**4)*a**4 - (b**4-a**4)) == 0
    error = q2+2*p2*b**2/a**2-6*a**2*b**2
    assert simplify(error*a**2*p2/b**2 - 2*(1-a**4)) == 0
    units = (1, -1, I, -I)
    lines = []
    for u, v in product(units, repeat=2):
        binary = x**4+y**4+(u*x+v*y)**4
        half = (u*x)**2+u*v*x*y+(v*y)**2
        assert expand(binary-2*half**2) == 0
        assert Poly(half.subs(y, 1), x).discriminant() != 0
        lines.append((u, v, -1))
    # A zero coefficient forces the other ratio to be a fourth root of -1.
    for i, u in product(range(3), units):
        zeta = u*(1+I)/sqrt(2)
        assert expand((zeta*x)**4+x**4+y**4) == y**4
        line = [0, 0, 0]
        line[i], line[(i+1) % 3] = 1, -zeta
        lines.append(tuple(line))
    assert len(set(lines)) == 28
    def incidences(point):
        return sum(expand(sum(p*q for p, q in zip(point, line))) == 0 for line in lines)
    assert incidences((1, 2, 4)) == 0
    assert incidences((1, 1, -2)) > 0
    assert incidences((1, 0, 0)) == 4
    for point in [(1, 2, 4), (1, 1, -2), (1, 0, 0)]:
        assert sum(z**4 for z in point) != 0
    tangent_only = (1, 1, (1+I)*2**Rational(-1, 4))
    assert expand(sum(z**4 for z in tangent_only)) == 0
    assert incidences(tangent_only) == 0
    print("Fermat quartic: 16 ordinary bitangents, 12 hyperflex tangents, four incidence controls.")


if __name__ == "__main__":
    check_rotation()
    check_angles()
    check_genus_two()
    check_quartic()
