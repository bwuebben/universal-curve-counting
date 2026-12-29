"""Reproduce the survey examples. Run with uv run --no-project --with sympy python check_examples.py."""
from sympy import symbols, Integer, expand, factor, cancel

def disk_coefficient(pair, c, other, k):
    """Contribution of one filling to the normalized disk vertex, exchange paper section 2."""
    z = symbols("z")
    p = Integer(c * other)
    E = p**(-pair[0]) + z**(-1) * p**(-pair[1])
    Edual = p**pair[0] + z * p**pair[1]
    E0 = 1 + 1/z
    delta = cancel((E - E0 - (1-z)*(E*Edual - E0*(1+z))) / (1-p))
    # Separate formal weights before substituting numbers. Opposite weights
    # cannot in general be combined additively inside R.
    P = symbols("P")
    U = {(0,1): 1/P + z - z**2, (0,2): 1/P + 1/P**2 + (1+P)*(z-z**2),
         (1,1): (1+1/z)/P}[pair]
    assert cancel(delta - U.subs(P,p)) == 0
    R = Integer(c)**(-sum(pair))
    for term in expand(U).as_ordered_terms():
        sign, w = term.as_coeff_Mul()
        assert abs(sign) == 1
        w = w.subs(P,p)
        R *= ((1-c*w)/(1-w))**sign
    def F(v):
        return 1 + (1-c)*v/(1-p) + (1-c)*(1-c*p)*v**2/((1-p)*(1-p**2))
    return expand(cancel(R).series(z,0,k+1).removeO()*F(z)*F(z**2)).coeff(z,k)

weights = [disk_coefficient((0,1),2,-1,2),disk_coefficient((0,2),-1,2,1),disk_coefficient((1,1),-1,2,1)]
assert weights[0] == weights[1]+weights[2]
print("Disk contributions",weights)
q,t = symbols("q t")
s = 2+q+1/q

def common(w,T):
    return (1+w)**4/(w*(1-w*T)*(1-w/T))

def omega(a):
    one = common(q,t)*t**(-a)
    second = common(-q**2,-t**2)*(-t**2)**(-a)
    two = common(q,t)*t**(-3*a)*(q**(-a)*common(q**2*t,t)+q**a*common(q**2/t,t))
    return factor((two-(one**2+second)/2)/common(q,t))

balanced = omega(0)
assert cancel(balanced - ((t+1/t)*(q**2+1+1/q**2)+4)) == 0
assert cancel(balanced.subs(t,-1) - (-2+8*s-2*s**2)) == 0
assert cancel(omega(1).subs(t,-1) - (2+7*s-6*s**2+s**3)) == 0
assert cancel(s*balanced.subs(t,-1)-(8*s**2-2*s)+2*s**3) == 0
print("Three genus expansions and the two-weight character agree.")

# Keep both handle characters independent until after the subtraction.
u, v = symbols("u v")
def handles(w, T, U, V):
    return (1+U*w)*(1+w/U)*(1+V*w)*(1+w/V)/(w*(1-w*T)*(1-w/T))

corner = handles(q,t,u,v)
adams = handles(-q**2,-t**2,u**2,v**2)
hooks = handles(q**2*t,t,u,v) + handles(q**2/t,t,u,v)
full = cancel(hooks - (corner**2+adams)/(2*corner))
assert cancel(full - ((t+1/t)*(q**2+1+1/q**2)+u+1/u+v+1/v)) == 0
assert cancel(full.subs({u:1,v:1}) - balanced) == 0
pair = full.subs({u:-t,v:-t})
assert cancel(pair - (t+1/t)*(q**2-1+1/q**2)) == 0
assert cancel(pair.subs(t,-1)-balanced.subs(t,-1)) == 0
assert balanced.subs({q:1,t:1}) == 10
assert expand(balanced.subs(q,t)).coeff(t,-1) == 2
print("Independent handle characters, pair specialization and diagonal agree.")

# Arithmetic of the pencil example, given the geometric strata in Paper 4.
e_surface = 3+10
e_hilbert_square = e_surface*(e_surface-1)//2 + 2*e_surface
assert e_hilbert_square == 104
assert -4*e_surface == -52
assert 3*e_hilbert_square + 6 + 2 + 2 == 322
print("Pencil arithmetic agrees.")

# The double. In the letter model the map sends c to f. The
# associated graded sets only that entry to zero.
from sympy import zeros, Rational, simplify, sqrt, atan, pi, diff

arrows = zeros(6)
for i,j in [(0,1),(1,2),(2,5),(3,4),(4,5)]:
    arrows[j,i] = 1
assert [(arrows**i).rank() for i in range(1,5)] == [4,2,1,0]
arrows[5,2] = 0
assert [(arrows**i).rank() for i in range(1,5)] == [4,2,0,0]
assert 4*Rational(1,2)**3 == Rational(1,2)
S = 1+q**2+q**-2
pole = (u/t)*(v/t)*((q*t)**2+t**2+(t/q)**2)
assert cancel(t*pole/(u*v)-t*S) == 0
ordinary = cancel(balanced-t*S)
assert cancel(ordinary-S/t-4) == 0
assert ordinary.subs({q:1,t:1}) == 7
print("Cube, normalized pole and other seven weights agree.")

# The triple. Forget handle weights in the Hodge table. The rows
# below enumerate, for each type, its Lefschetz lengths minus one.
types = (1,4,5,10)
rows = [((4,2,0,0),(3,1),(2,),(0,)), ((3,1),(2,0),(1,),()),
        ((2,),(3,),(),()), ((5,),(),(),())]
def character(row):
    return expand(sum(dim*sum(q**j for a in strings for j in range(-a,a+1,2))
                      for dim,strings in zip(types,row)))
polys = [character(row) for row in rows]
assert [p.subs(q,1) for p in polys] == [59,32,19,6]
table = expand(polys[0]+sum(polys[i]*(t**i+t**-i) for i in range(1,4)))
assert table.subs({q:1,t:1}) == 173
assert table.coeff(q,5) == t**3+t**-3
assert polys[0].coeff(q,0) == 19
assert [sum(polys[abs(e)].coeff(q,-1-e) for e in group)
        for group in [range(-3,0),[0],range(1,4)]] == [12,8,8]
print("Triple, perverse extremes, middle and degree minus one agree.")

# Single elliptic crossing. Here q records the Euler characteristic.
def node(y, content):
    return 1-(1-y)*(1-1/y)*sum(y**c for c in content)
assert expand(node(-q,(0,1))+node(-q,(0,-1))) == q**-2+q**2
assert -0+2*(1-(-1)) == 4
# Prepared energy. The antiderivative vanishes at zero.
E = symbols("E",positive=True)
cdf = 2/pi*(atan(sqrt(E))+sqrt(E)/(1+E))
assert simplify(diff(cdf,E)-2/(pi*sqrt(E)*(1+E)**2)) == 0
assert simplify(cdf.subs(E,1)-Rational(1,2)-1/pi) == 0
print("Surface cancellation, weight jump and energy CDF agree.")

# At the first weight of failure, compare the spatial characters.
# Derive both using independent descriptions of the representations.
plane = 2 + q + 1/q
periods = expand(S*plane**2)
assert periods.subs(q, 1) == 48
assert expand(polys[0]-periods) == 11
def singlets(p):
    return p.coeff(q,0)-p.coeff(q,2)
assert (singlets(polys[0]),singlets(periods)) == (12,1)
harm = [int(polys[abs(e)].subs(q,1)) for e in range(-3,4)]
ord_dims = harm[:3]+[11,0,0,0]
assert sum(ord_dims)==68 and sum(harm)-sum(ord_dims)==105
assert [h-o for h,o in zip(harm,ord_dims)] == [0,0,0,48,32,19,6]
print("Triple class map, twelve spatial singlets and one singlet in its kernel agree.")

# Cosine transform with E=k^2/4. Check both orders against the point.
from sympy import Matrix, limit, oo
k = symbols("k", positive=True)
amp = 4*sqrt(2/pi)/(4+k**2)
assert simplify(amp.subs(k,2*sqrt(E))**2/sqrt(E)-diff(cdf,E)) == 0
assert limit(cdf,E,oo)==1
x,y = symbols('x y')
assert Matrix([0,x]).dot(Matrix([diff(x*y/2,z) for z in (x,y)])) == x*x/2
assert Rational(1,36)-Rational(1,72)==Rational(1,72)
print("Energy normalization, contraction and signed amplitude agree.")

# Rank one in Iqbal et al., (2.9)-(2.10), rescaled degree, g=2, p=-1.
# Expand the product of the two brackets before replacing y.
def bracket_product(X, y):
    return X + 1/X - t/y - y/t

for arm,leg in [(0,0),(1,0),(0,1)]:
    qi,ti = q*t,q/t
    X = q**(arm+leg+1)*t**(arm-leg)
    assert cancel(qi**(arm+1)*ti**leg-X*t) == 0
    assert cancel(qi**arm*ti**(leg+1)-X/t) == 0
    ratio = bracket_product(X,-t*u)*bracket_product(X,-t*v)/bracket_product(X,1)
    assert cancel(ratio-handles(X,t,u,v)) == 0
massless = full.subs({u:-1/t,v:-1/t})
assert cancel(massless-pair) == 0
assert cancel(balanced-massless-2*(t+1/t)-4) == 0
print("The two specializations of the rank-one partition function agree at t=-1.")

# Fifth edition. The heat kernels below include the constant potential m**2/4.
from sympy import exp, erf, erfc, log
import mpmath as mp
r, rp, beta, R = symbols("r rp beta R", positive=True)
m = symbols("m", real=True)
def G(a):
    return exp(-a**2/beta - beta*m**2/4)/sqrt(pi*beta)

def F(a):
    return exp(-m*a)*erfc(a/sqrt(beta)-m*sqrt(beta)/2)/2

def vanishes(expr):
    assert simplify(expand(expr)) == 0, expr

vanishes(diff(F(r),r)+G(r)+m*F(r))
even = G(r-rp)+G(r+rp)+2*m*F(r+rp)
odd = G(r-rp)-G(r+rp)
vanishes((diff(even,r)+m*even).subs(r,0))
vanishes(odd.subs(r,0))
for K in (even, odd):
    vanishes(4*diff(K,beta)-diff(K,r,2)+m**2*K)
vanishes((even-odd).subs(rp,r)+diff(F(2*r),r))
vanishes((F(0)+F(0).subs(m,-m)).rewrite(erf)-1)
vanishes(2*(F(0)-F(2*R)).subs(m,0).rewrite(erf)-erf(2*R/sqrt(beta)))

# Independently integrate the image correction in its original variable.
with mp.workdps(38):
    for mass,time,radius in [(0,1,2),(1,2,3),(2,1,1),(1,7,1)]:
        both = mp.mpf(0)
        for signed in (mass,-mass):
            def endpoint(a):
                return mp.quad(lambda v: mp.exp(signed*v-(a+v)**2/time-time*signed**2/4),
                               [0,mp.inf])/mp.sqrt(mp.pi*time)
            both += endpoint(0)
            analytic = (F(0)-F(2*radius)).subs({beta:time,m:signed}).evalf(36)
            assert abs(endpoint(0)-endpoint(2*radius)-mp.mpf(str(analytic))) < mp.mpf('1e-31')
        assert abs(both-1) < mp.mpf('1e-31')
print("Two rays: heat equations, domains, cutoff identity and opposite signs agree.")

# A flux derivative and the quadratic term on the genus-two Jacobian.
kap, y, H1, H2, R1, R2, theta = symbols('kap y H1 H2 R1 R2 theta')
root = (1-y/kap)/(1-y)
assert cancel(-y*(root-1/kap)/(1-root)-1) == 0
assert cancel(-y*diff(log(-sqrt(kap)*root),y)-(1/kap-1)*y/((1-y)*(1-y/kap))) == 0
mixture = (H1*exp(theta*R1)+H2*exp(theta*R2))/(H1+H2)
assert cancel(diff(log(mixture),theta,2).subs(theta,0)-H1*H2*(R1-R2)**2/(H1+H2)**2) == 0
print("Rank-one theta class and normalized two-vacuum logarithm agree.")

# Two Wick assignments to distinct diagonal entries. The sign records order.
from itertools import permutations
def minor_word(pos):
    # Only the diagonal monomial of det Y contributes. Each trace sums over colours.
    def contract(trace_position, trace_colour, y_colour):
        if trace_colour != y_colour:
            return 0
        return Rational(1 if trace_position < 1 else -1, 2)
    return sum(contract(pos[0],i,a)*contract(pos[1],j,b)
               for i in (1,2) for j in (1,2) for a,b in permutations((1,2)))
assert minor_word((0,0)) == Rational(1,2)
assert minor_word((0,2)) == -Rational(1,2)
assert cancel(2*s**2*(4-s)-s**2/2 - (Rational(15,2)*s**2-2*s**3)) == 0
assert balanced.subs({q:1,t:1}) == 10 and massless.subs({q:1,t:1}) == 2
v = symbols("v", nonnegative=True)
moment = 2*(atan(v)-v/(1+v**2))/pi
assert simplify(diff(moment,v)-4*v**2/(pi*(1+v**2)**2)) == 0
assert moment.subs(v,0)==0 and simplify(moment.subs(v,1)-Rational(1,2)+1/pi)==0
assert limit(moment,v,oo)==1
print("Order, winding, signed specializations and fraction of energy below the mean agree.")
