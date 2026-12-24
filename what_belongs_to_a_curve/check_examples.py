"""Reproduce the two-box examples. Run with uv run --no-project --with sympy python check_examples.py."""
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
