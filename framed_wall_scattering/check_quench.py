"""Analytic checks for the scalar model in section 3. No gauge theory inputs."""
import sympy as s

r, k, x, E = s.symbols('r k x E', positive=True)
a, xi = s.symbols('kappa xi', real=True)
g = (1-(1-xi)/(a-xi)*s.exp(2*(1-a)*r))/(a**2-1)
h = g.diff(r)/2+(xi-1)*g
assert s.simplify(h.subs(r,0)) == 0
assert s.simplify(-h.diff(r)/2+(1+xi)*h+(a*a-xi*xi)*g-1) == 0
def avg(expr):
    # Under 4 exp(-4r) dr, the mean of exp(2j(1-a)r) is 2/(2+j(a-1)).
    poly=s.Poly(s.expand(expr.subs(s.exp(2*(1-a)*r),x)),x)
    return sum(v*2/(2+j*(a-1)) for (j,),v in poly.terms())
st=(a+2-xi)/((a+1)**2*(a-xi))
assert st.subs({xi:0,a:2}) == s.Rational(2,9)
assert s.factor(avg(g)-st) == 0
assert s.factor(avg(2*g-h*h-(a*a-xi*xi)*g*g)-st) == 0
f=32*(1-xi)**2*k*k/(s.pi*(k*k+4)**2*(k*k+4*xi*xi))
energy=k*k/4+xi**2
assert s.simplify(f.subs(k,2*x)*2-4*(1-xi)**2*x*x/(s.pi*(x*x+xi*xi)*(1+x*x)**2)) == 0
assert s.simplify(f/(k/2)-2*(1-xi)**2*(k/2)/(s.pi*energy*(1+energy-xi*xi)**2))==0
# Even, integrable rational functions. Sum residues in the upper half-plane.
def half_integral(f,poles):
    return s.simplify(s.pi*s.I*sum(s.residue(s.cancel(f),k,2*s.I*b) for b in set(poles) if b>0))
for t in map(s.Rational,['-2','-1','-1/2','0','1/2','1','2']):
    p=4*t/(1+t)**2 if t>0 else 0
    ff=f.subs(xi,t)
    poles=[1,abs(t)]
    assert half_integral(ff,poles)+p==1
    assert half_integral(ff*energy.subs(xi,t),poles)==(1-t)**2
    # Choose kappa=3 to keep this check rational, q^2=9-t^2.
    assert s.simplify(half_integral(ff/(9+k*k/4),poles+[3])+p/(9-t*t)-st.subs({xi:t,a:3}))==0
    if t==s.Rational(1,2): assert (p,p*p)==(s.Rational(8,9),s.Rational(64,81))
print("Robin condition, forcing, variational identity, density, seven masses, means and transforms passed.")
