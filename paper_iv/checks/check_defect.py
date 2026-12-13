"""Check the dimension change on parameter thickenings by ordinary local standard bases in x,y,s.
Run sage -python check_defect.py. No initial weighted ideal is used.
"""
from sage.all import singular


def calculate(k, m, d, b, a):
    h = m*(k-1)-1-d
    g = '+'.join(f'x^{m*j}*y^{k-1-j}' for j in range(k))
    label = f'r{k}m{m}d{d}b{b}a{a}'
    data = singular.eval(f"""
ring {label}=0,(x,y,s),ds;
poly f=y^{k}-x^{m*k}-s^{b}*x^{h}*({g});
ideal j=diff(f,x),diff(f,y),s^{a};
vdim(std(j)); vdim(std(j+ideal(f)));
""")
    mu = (m*k-1)*(k-1)
    milnor, tau = map(int, data.split())
    assert milnor == a*mu
    assert tau == (mu-d)*a + d*min(a, b)
    return tau


if __name__ == '__main__':
    total = 0
    for k, m, d, b in ((3,4,2,3), (3,9,7,4), (4,6,3,5), (5,5,2,4), (6,7,5,3), (8,6,4,4)):
        for a in range(1, b+3):
            lengths = [calculate(k,m,d,e,a) for e in (b, b+1)]
            total += 2
            assert lengths[1]-lengths[0] == (a > b)*d
            if a == b+1:
                print(f'k={k}, m={m}, d={d}: first distinction mod s^{a}, lengths {lengths}')
    print(f'PASS: {total} comparisons with the three-variable Jacobian lengths. Later parameter powers agree through the previous precision.')
