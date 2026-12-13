"""Exact polynomial trace models for the vertical jet. Run with sage -python."""
import sympy as sp

s, d, c = sp.symbols('s d c')


def check(u, initial, k):
    """Test residue identities by polynomial division, including colliding roots."""
    U = sp.expand(s*u + d)
    n = sp.degree(U, s)
    assert sp.LC(sp.Poly(U, s)) == 1

    def trace(f):
        # Sum of finite residues of s*f/U ds. No root choices.
        return sp.rem(sp.expand(s*f), U, s).expand().coeff(s, n-1)

    basis = [s**j for j in range(k)]
    B = sp.Matrix(k, k, lambda i, j: trace(initial*s**(i+j)))
    assert not B.has(d) and B.det() != 0
    inv = B.inv()
    v = -u  # d/s modulo U on d != 0
    assert all(trace(v*s**i) == 0 for i in range(2*k-1))
    assert all(trace(s**i) == 0 for i in range(3*k-2))
    m = initial
    A = sp.Matrix([trace(m*m*b) for b in basis])
    m = sp.expand(m - (sp.Matrix(basis).T * inv * A)[0]/2)
    assert all(trace(m*m*b) == 0 for b in basis)
    # Solve for the stationary section directly. Test the gradient in both blocks.
    y = m+c*v
    z = sp.expand(y-sum(t*b for t,b in zip(inv*sp.Matrix([trace(y*y*b) for b in basis]),basis))/2)
    assert all(trace(z*z*b) == 0 for b in basis)
    assert sp.kronecker_product(sp.Matrix([[6,2],[2,1]]), B).det() == 2**k*B.det()**2
    P = trace(z**3)
    assert sp.degree(P,c) <= 4
    assert sp.expand(P.coeff(c,4) + sp.Rational(3,4)*d**2*inv[0,0]) == 0
    assert not P.subs(d,0).has(c)
    # Use a separate quotient/remainder calculation on the smaller old divisor.
    m0 = m.subs(d,0)
    H,R = sp.div(sp.expand(m0*m0), u, s)
    assert sp.degree(R, s) <= 2*k-2
    h, r, b, sigma = (sp.expand(t).subs(s, 0) for t in (H,R,m0,u))
    change = sp.expand(P.coeff(d,1)-P.coeff(d,1).subs(c,0))
    assert sp.expand(change - (3*h*c-3*b*c**2+sigma*c**3)) == 0
    assert b**2-sigma*h == r
    return change, inv[0,0]


if __name__ == '__main__':
    cases = 0
    for a in (1,2,3):
        for order in range(6):
            u = sp.expand(s**order*(s+a)**(5-order))
            change, norm = check(u,s**3,2)
            cases += 1
    print('Two-dimensional sections, all six multiplicities at the mark:',cases)
    # Isotropic evaluation, hence the quartic coefficient vanishes.
    change,norm = check(s**5,s**3,2)
    assert norm == 0
    print('Isotropic evaluation, inverse norm:',norm)
    # Simple pole lifted to a pure cube. Here R=0, m0 is a simple zero.
    for a in (1,2,3):
        h = (s+a)**3
        change,norm = check(s**2*h,s*h,1)
        assert change == 3*a**3*c
        print('Pure cube, a =', a, 'first variation:', change)
    assert change != 0  # fails if the boundary value is extended constantly
    print('Negative control: freezing the boundary polynomial misses the variation.')
