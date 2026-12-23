"""Exact checks of the linear algebra and the two-box comparison.

Run with SymPy, e.g. uv run --no-project --with sympy python -B check.py
The geometric input is stated in the paper. No data files are required.
"""
from sympy import Matrix, cancel, eye, expand, symbols, zeros

q, t, u, v, z = symbols("q t u v z")


def cells():
    # Degrees and Euler numbers from Chern classes of complete intersections.
    for r, target in [(2, 0), (3, 24)]:
        C = (1+z)**6/(1+2*z)**r
        assert 2**r * C.series(z, 0, 6-r).coeff(z, 5-r) == target
    # The three circles and the single relation between them.
    circles = Matrix([[0,1,-1],[-1,0,1],[1,-1,0]])
    assert circles.rank() == 2
    assert circles.nullspace() == [Matrix([1,1,1])]


def rows():
    # Choose a basis of V with first vectors nu_+,nu_- and h=-nu_+-nu_-.
    I = eye(7)
    vp, vm = I[:,0], I[:,1]
    h = -vp-vm
    restriction = Matrix.hstack(h, vp, vm)
    gysin = Matrix([1,1,1])
    assert restriction * gysin == zeros(7,1)
    assert restriction.rank() + gysin.rank() == 3
    assert 7 - restriction.rank() == 5
    # Projection V -> V/D, lifts of nearby classes modulo the two lines.
    proj = I[2:,:]
    assert proj*restriction == zeros(5,3)
    maps = []
    for direction in (0,1):
        lift = I[:,[j for j in range(7) if j != direction]]
        c = proj*lift
        for a in (-5,0,3):
            other = lift + I[:,direction]*Matrix([[a,1,-2,4,0,3]])
            assert proj*other == c
        assert c.rank() == 5 and c.nullspace() == [eye(6)[:,0]]
        maps.append(c)
    # Compact supports on one line. In the middle row degree -1 maps
    # to the lower five classes and the upper five map to degree +1.
    for c, d in (maps, maps[::-1]):
        incoming = c.col_join(zeros(9,6))
        outgoing = zeros(6,9).row_join(d.T)
        assert outgoing*incoming == zeros(6,6)
        mid = (6-incoming.rank(),14-incoming.rank()-outgoing.rank(),6-outgoing.rank())
        assert mid == (1,4,1)
        outer, odd = (1,0,1), (0,0,0)
        table = [outer, odd, mid, odd, outer]
        poly = sum(dim*q**j*t**e for j,row in enumerate(table,-2)
                   for e,dim in enumerate(row,-1))
        assert sum(map(sum,table)) == 10
    # The regular representation in H^2(Theta), projected to each
    # character. On each nontrivial part both restrictions are isomorphisms.
    signs = Matrix(16,16,lambda i,j: (-1)**bin(int(i)&int(j)).count('1'))
    assert signs*signs.T == 16*eye(16)
    for i in range(1,16):
        restriction = Matrix.vstack(signs[i,:],signs[i,:]).T
        assert restriction.rank() == 1
        assert restriction.cols-restriction.rank() == 1
        assert restriction.T.rank() == 1
    return poly


def boxes():
    def P(x):
        return ((1+u*x)*(1+x/u)*(1+v*x)*(1+x/v)
                / (x*(1-x*t)*(1-x/t)))
    k1 = P(q)
    k2 = k1*(P(q*q*t)+P(q*q/t))
    psi = k1.subs({q:-q*q,t:-t*t,u:u*u,v:v*v},simultaneous=True)
    answer = cancel((k2-(k1*k1+psi)/2)/k1)
    assert expand(answer-(q**2+1+q**-2)*(t+t**-1)-u-u**-1-v-v**-1) == 0
    return answer.subs({u:1,v:1})


if __name__ == "__main__":
    cells()
    F = rows()
    assert expand(F-boxes()) == 0
    rival = F-t-1/t+q+1/q
    assert expand(rival.subs(q,t)-F.subs(q,t)) == 0 and expand(rival-F) != 0
    x = q+2+1/q
    full = x**2*F
    assert full.subs({q:1,t:1}) == 160
    assert expand(full.subs(t,-1)-(-2*x**4+8*x**3-2*x**2)) == 0
    print("Both support lines, the 15 nontrivial characters and the two boxes agree.")
    print("Reduced =", F)
    print("Full dimension 160. GV coefficients in genera 2, 3, 4 are -2, 8, -2.")
