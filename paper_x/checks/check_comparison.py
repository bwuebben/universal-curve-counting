"""Exact local algebra and Euler bookkeeping. Run with sage -python -B."""
import sympy as sp


def zero(expr):
    assert sp.cancel(expr) == 0, expr


def pairing(v, w):
    u, j, h, d = v
    U, J, H, D = w
    return u*D - 3*j*H + 3*h*J - d*U


def differential(v):
    u, j, h, d = v
    return -2*j**3/u + 3*j*h - u*d


def pole():
    u, j, h, d, a, b, c, t, s, ca, ct = sp.symbols('u j h d a b c t s ca ct')
    vec = (u, j, h, d)
    trans = (u, j+t*u, h+2*t*j+t**2*u, d+3*t*h+3*t**2*j+t**3*u)
    zero(differential(trans)-differential(vec))
    principal = (1, c, c**2, c**3)
    scaled = [x+s*y for x, y in zip(principal, vec)]
    zero(differential(principal))
    zero(sp.diff(differential(scaled), s).subs(s, 0) + pairing(principal, vec))
    # A single principal coefficient mismatch already breaks double-pole cancellation.
    zero(differential((1, c, c**2, c**3+1)) + 1)
    cube = (a**3, a*a*b, a*b*b, b**3)
    finite = [v*w for v, w in zip(cube, (ct, ca, -ca, -ct))]
    zero(-pairing(cube, finite)/2 - (a*b)**3*(ct-3*ca))
    for x in (a, b):
        zero(pairing(cube, [sp.diff(v, x) for v in cube]))
    print('Moving pole: triangular invariance, residue, tangent terms and split scalar pass.')


def corner():
    z, h, fw, fd, w, s, D, R = sp.symbols('z h fw fd w s D R')
    quadratic = w*(s-fw*w-fd*D-z*h*R)+z*z*D*R
    mat = sp.hessian(quadratic, (w, s, D, R))
    dw, ds, dD, dR = mat.inv()*sp.Matrix([0, 1, 0, 0])
    for x, y in zip((dw, z*ds, dD, dR), (1, 2*(z*fw+h*fd), h/z, fd/z**2)):
        zero(x-y)
    zero((z*ds).subs(fw, -h*fd/z))
    # Without isotropy the b-linear term survives.
    zero((z*ds).subs(fw, 1-h*fd/z) - 2*z)
    print('Corner: transverse inverse and b-linear coefficient pass with isotropy only.')
    C = sp.Symbol('C')
    for H in (0, 1):
        theta = 1-2*H
        for sigma in (0, 1):
            rho = 1 if sigma else theta
            correction = 1+rho-theta
            poly = C*sigma + C**2*H
            if poly == 0:
                complement = 0
            else:
                complement = 1-len(sp.roots(poly, C))
            affine = 1-2*complement
            assert affine == correction
            print('H, sigma, affine, correction, net:', H, sigma, affine, correction,
                  affine-correction)
    # In a monic cubic a double root alone does not force the second identity.
    y, l = sp.symbols('y l')
    poly = y**2*(y+l)
    zero(sp.discriminant(poly, y))
    zero(sp.diff(poly, y, 2).subs(y, 0)-2*l)
    print('Double-root control: discriminant zero, transverse second derivative 2*l.')


def pointwise():
    for r in (33, 42):
        sign = (-1)**r
        for kind, excluded, rank in [('ordinary', 2, r-1), ('projection', 1, r-2),
                                      ('differential', None, r-2)]:
            noncyclic = -2*sign
            hyperplane = sign*(1+(-1)**(r-1))
            finite = sign*(1+(-1)**(rank-1))
            old = noncyclic+hyperplane+finite
            pole = 0 if excluded is None else 2*sign*(1-excluded)*(1-(1+(-1)**(r-1)))
            assert old == (0 if kind == 'ordinary' else -2)
            assert old+pole == -2
            print('r, point, old, pole, total:', r, kind, old, pole, old+pole)


def strata(g):
    t = g-1
    k = 3*g+5
    r = 3*k
    D = 2-2*g
    sign = (-1)**r
    # Affine quadric retracts to the (r-1)-sphere. Projective complement is its quotient.
    quadric = 1 + (-1)**(r-1)
    pole_complement = (D-2*k-2*t)*(1-2)*(1-quadric) + 2*k*(1-1)*(1-quadric)
    boundary_complement = D*(quadric//2)
    graph = D*(r+1)
    affine = graph-2*(pole_complement+boundary_complement)
    vertical = (-sign)*(affine-graph)
    pole_value = 2*sign*pole_complement
    boundary_value = 2*sign*boundary_complement
    assert vertical == pole_value+boundary_value
    # Compute finite slopes independently via the rank drop of the projective hyperplane quadric.
    def proj_complement(rank):
        return (1+(-1)**(rank-1))//2
    exceptional = 2*k + 2*t
    finite = 2*sign*((D-exceptional)*proj_complement(r-1)
                     + exceptional*proj_complement(r-2))
    assert finite == -4*k-4*t-2*t*(1+sign)
    noncyclic = -2*D*sign
    measured = vertical+finite+noncyclic
    assert measured == 4*t
    assert measured-pole_value != measured
    assert measured + sign*graph != measured
    if g in (2, 3, 4, 5):
        print(g, r, pole_value, boundary_value, vertical, finite, noncyclic, measured)
    if g == 2:
        print('Genus two controls, omit pole open / subtract graph twice:',
              measured-pole_value, measured+sign*graph)


if __name__ == '__main__':
    pole()
    corner()
    pointwise()
    print('g r pole old-hyperplane vertical finite noncyclic sum')
    for genus in range(2, 101):
        strata(genus)
    print('Euler ledger for genera 2 through 100 agrees in both parities.')
    print('These tests do not construct the incidence chart or prove the nearby-cycle comparison.')
