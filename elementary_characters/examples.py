"""Exact calculations for the examples in the paper. Requires SymPy."""
from sympy import symbols, cancel, expand
q, t, u, v, T, z = symbols("q t u v T z", nonzero=True)

def P(x):
    return ((1+u*x)*(1+x/u)*(1+v*x)*(1+x/v) /
            (x*(1-x*t)*(1-x/t)))

def second(a):
    c = P(q)
    row = q**(-a)*t**(-3*a)*P(q**2*t)
    col = q**a*t**(-3*a)*P(q**2/t)
    adams = c.subs({q: -q**2, t: -t**2, u: u**2, v: v**2}, simultaneous=True)
    return cancel(row+col-(t**(-2*a)*c+(-t**2)**(-a)*adams/c)/2)


def partitions(size, ceiling):
    if not size:
        yield ()
    for a in range(1, min(size, ceiling)+1):
        for rest in partitions(size-a, a):
            yield (a,) + rest


def check_profiles():
    """Check the change of fibre volume and the partition exponents."""
    count = 0
    for r in range(1, 13):
        for b in partitions(r, r):
            m = len(b)
            a = sum(n*n for n in b)
            k = sum(i*n for i, n in enumerate(b))
            arms = legs = 0
            for i, row in enumerate(b):
                for j in range(row):
                    arms += row-j-1
                    legs += sum(s > j for s in b[i+1:])
            assert a == r + 2*arms and k == legs
            b += (0,)
            change = sum((j-i)*b[i]*(b[j]-b[j+1])
                         for i in range(m) for j in range(i+1, m))
            assert r*r - 2*change == a
            assert 1 <= a <= r*r and 0 <= k <= r*(r-1)//2
            count += 1
    print(f"Fibre volume and exponents agree on {count} profiles through rank 12.")


def check_double():
    # v is the second handle letter here, s in the paper.
    x = symbols("x", nonzero=True)
    y = T**2/x
    omega = second(0)
    assert expand(omega-(t+1/t)*(q**2+1+q**-2)-u-1/u-v-1/v) == 0
    assert omega.subs({q:1, t:1, u:1, v:1}) == 10
    pair = omega.subs({u:-t, v:-t})
    assert expand(pair-(t+1/t)*(q**2-1+q**-2)) == 0
    hodge = omega.subs({q:1/T, t:1/T, u:-x/T, v:-x/T})
    assert cancel(hodge-(T**3+2*T+2/T+T**-3-2*(x+y)/T)) == 0
    plus, minus = second(1), second(-1)
    assert cancel(plus.subs(t,1/t)-minus) == 0
    assert cancel(plus.subs({q:1/T,t:1/T})-minus.subs({q:T,t:T})) == 0
    assert cancel(plus.subs({q:T,t:T})-minus.subs({q:T,t:T})) != 0
    for c in (omega, plus, minus):
        assert expand(c.subs({q:-q,t:-t,u:-u,v:-v})+c) == 0
    print("Rank two agrees for the balanced double, the two evaluations,")
    print("sign parity and the reversal of the two unequal twists.")


if __name__ == "__main__":
    check_profiles()
    check_double()
