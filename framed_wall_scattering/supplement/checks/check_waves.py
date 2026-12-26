"""Finite tests of the scattering and signed band calculations. No analytic proof."""
from itertools import product
from fractions import Fraction as Fr
import mpmath as mp
from sympy import I, Matrix, Rational as R, diag, eye, zeros, symbols, simplify

mp.mp.dps = 42


def cap():
    # Left I and right I on a quaternion. Test the differential conjugation.
    left = Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]])
    right = Matrix([[0,-1,0,0],[1,0,0,0],[0,0,0,1],[0,0,-1,0]])
    x = Matrix(symbols("x0:4", real=True))
    g = (x.T*left*right*x)[0]/2
    grad = Matrix([g.diff(y) for y in x])
    sym = eye(4)-I*left
    assert ((-I*sym*grad - sym*right*x).expand() == zeros(4,1))
    assert (-I*sym*grad + sym*right*x).expand() != zeros(4,1)
    # Test both graph blocks on a 3-term nilpotent differential with
    # nontrivial kernel, after a nonunitary conjugation. A single complex
    # differential on one space suffices for the graph identity.
    q = Matrix([[0,1,I],[0,0,0],[0,0,0]])
    assert q*q == zeros(3)
    for B in (diag(1,2,3),Matrix([[3,1,I],[1,4,0],[-I,0,5]])):
        z = B.inv()*q*B
        for S in (1,7,109):
            P = (eye(3)+S**2*(z+z.H)**2).inv()
            blocks = []
            for t,C in ((q,B.inv()),(q.H,B)):
                A = C.row_join(zeros(3)).col_join(zeros(3).row_join(C))
                J = eye(3).col_join(S*t)
                U = A*J
                graph = U*(U.H*U).inv()*U.H
                blocks.append(graph[:3,:3])
            assert (blocks[0]+blocks[1]-eye(3)-P).applyfunc(simplify)==zeros(3)
    print("Quaternion commutator, two conjugations and six exact graph pairs passed.")


def scattering():
    # Order the two outward spaces by ray, then use the Γ-identified
    # inward spaces. Evaluate the original wave-operator table and the
    # two missing-norm tests. All 8 incoming states include both partners.
    g = zeros(4).row_join(eye(4)).col_join(eye(4).row_join(zeros(4)))
    c = diag(eye(4),-eye(4))
    assert c*g == -g*c and g*g == eye(8)
    switch = zeros(2).row_join(eye(2)).col_join(eye(2).row_join(zeros(2)))
    for label,A,defect,lost in (
        ("identity",eye(4),0,0),
        ("transmission",switch,16,0),
        ("reversed",-eye(4),32,0),
        ("loss",R(3,5)*eye(4),R(32,25),R(128,25)),
        ("complex phase",I*eye(4),16,0)):
        # Negative momentum block equals A.H by parity.
        H = zeros(4).row_join(A).col_join(A.H.H.row_join(zeros(4)))
        assert H*g == g*H and H*c == -c*H
        d = H-g
        assert (d.H*d).trace().expand()==defect
        assert (eye(8)-H.H*H).trace()==lost
        print(label, "HS squared defect", defect, "missing norm",lost)
    # Physical incoming/outgoing interferences of constant models.
    for phase,expected in ((1,1),(-1,-1),(0,0)):
        b = mp.mpf(3)/4
        g0 = lambda r: mp.exp(-r**2/b)/mp.sqrt(mp.pi*b)
        got = mp.quad(lambda r: 2*2*phase*g0(2*r),[0,1,4,mp.inf])
        assert abs(got-expected)<mp.mpf("1e-32")
    # An advance a adds a nonzero term at fixed heat length. Both orders
    # below use a smooth finite-length test before sending the cutoff out.
    for a in (-2,2):
        for M in (1,5,17):
            def kernel(x):
                return mp.exp(-((x-a)/M)**2)/(mp.sqrt(mp.pi)*M)
            u = mp.quad(lambda r: 4*kernel(2*r), [0,1,M+1,8*M,mp.inf])
            assert abs(u-1-mp.erf(mp.mpf(a)/M)) < mp.mpf("1e-32")
    print("Three constant interference controls and six shifted heat kernels passed.")


def local():
    # Noncommuting 4 x 4 matrices and explicit jets in the physical variable.
    s = symbols("s", real=True)
    c = diag(1,1,-1,-1)
    l = Matrix([[0,0,1,I],[0,0,-I,2+s],[1,I,0,0],[-I,2+s,0,0]])
    assert l.H==l and c*l==-l*c
    f = 1+s+2*s**2
    u = Matrix([1+I*s,s**2,I-s,s-3*I])
    def Q(v):
        return -I*c*v.diff(s)/2+l*v
    v = Matrix([[1+I*s,0],[s,0],[0,1-s],[0,I+s*s]])
    gamma = Matrix([[0,1],[1,0]])
    cin = diag(1,-1)
    t = Q(v)
    A = v*gamma*f*v.H
    rhs = (t*f*gamma*v.H + v*f*gamma*t.H-I*v*cin*f.diff(s)*gamma*v.H/2)*u
    assert (Q(A*u)+A*Q(u)-rhs).expand()==zeros(4,1)
    for e in (-1,1):
        a = v[:,(1-e)//2]
        assert c*a == e*a
        B = Matrix([s+1,s**2-I,-s+I,s**3])
        lhs = Q(B*f*a.H*u)-B*f*a.H*Q(u)
        rhs = (l*B*f*a.H*u-(eye(4)-e*c)*B*f*a.H*Q(u)
               -I*c*B.diff(s)*f*a.H*u/2-I*c*B*f.diff(s)*a.H*u/2
               -e*c*B*f*Q(a).H*u)
        assert (lhs-rhs).expand()==zeros(4,1)
        wrong = rhs-2*e*c*B*f*a.H*Q(u)
        assert (lhs-wrong).expand()!=zeros(4,1)
        assert ((c-e*eye(4))*l.inv()*(eye(4)-e*c)).applyfunc(simplify)==zeros(4)
    print("Signed anticommutator and both velocity commutators on variable jets passed.")
    print("Wrong source orientation in the second inverse rejected.")


def powers():
    for alpha in (Fr(1,1000),Fr(1,12),Fr(1,4)):
        eta,beta = alpha/20,alpha/320
        assert eta/2-2*beta>beta>0
        assert -Fr(1,4)+alpha/2<0
        assert 1+Fr(3,2)-alpha/4+(3+alpha)/2 == 4+alpha/4
        assert alpha/16>eta
    nu=Fr(1,10)
    errors = [3+Fr(5,4),6-Fr(3,2),4+nu/4,4+nu,5-Fr(3,4)-nu,6-3*nu]
    assert min(errors)==4+Fr(1,40)
    print("Least excess exponent in the second inversion",min(errors)-4,
          "in h and", (min(errors)-4)/4, "in scalar length.")


if __name__ == "__main__":
    cap()
    powers()
    scattering()
    local()
