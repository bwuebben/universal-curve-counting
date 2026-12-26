"""Exact checks of the limiting packet, including both Fourier signs."""
from sympy import Matrix, diag, eye, exp, integrate, oo, pi, atan, symbols, diff, sqrt, simplify

k, r, E, t = symbols('k r E t', positive=True)
pdf = 2/(pi*sqrt(E)*(1+E)**2)
cdf = 2/pi*(atan(sqrt(E))+sqrt(E)/(1+E))
assert simplify(diff(cdf,E)-pdf) == 0
assert simplify(cdf.subs(E,1)-pi/(2*pi)-1/pi) == 0
amp2 = 32/(pi*(4+k**2)**2)
assert simplify(pdf.subs(E,k*k/4)*k/2-amp2) == 0
assert integrate(amp2,(k,0,oo)) == 1
assert integrate(k**2*amp2/4,(k,0,oo)) == 1
assert integrate(4*exp(-4*r),(r,0,oo)) == 1
assert integrate(4*exp(-4*r*r/t)/sqrt(pi*t),(r,0,oo)) == 1

# Diagonal reflection. c interchanges H,C. A signed momentum p
# at a signed large time t is on the half with sign p*t.
c = Matrix([[0,1],[1,0]])
gamma = diag(1,-1)
for ray in [-1,1]:
    plus = (eye(2)+ray*c)/2
    minus = eye(2)-plus
    columns = {}
    for time in [-1,1]:
        columns[time] = []
        for momentum in [1,-1]:
            side = momentum*time
            assert side*momentum == time
            unfold = eye(2) if side==1 else gamma
            coefficient = plus if side==1 else gamma*minus
            assert plus*coefficient == coefficient
            assert unfold*coefficient == (eye(2)+side*ray*c)/2
            columns[time].append(coefficient)
        a,b = columns[time]
        assert a.T*a+b.T*b == eye(2)
    for incoming,outgoing in zip(columns[-1],columns[1]):
        assert incoming == outgoing*gamma
print("Position norm, change of variables, CDF, mass, mean, heat integral and both signs on both rays agree.")
