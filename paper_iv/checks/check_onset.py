"""Homogeneous deletion matrices for the initial maps for the onset of detection.
Run python3 check_onset.py. Use one splitting field for every k <=14.
No use of the interpolation functional in the proof.
"""
from math import comb, lcm, isqrt

P = 4324321
assert all(P % d for d in range(2, isqrt(P)+1))
assert (P-1) % lcm(*range(1, 15)) == 0


def roots(k):
    for a in range(2, P):
        w = pow(a, (P-1)//k, P)
        ans = [pow(w, i, P) for i in range(k)]
        if len(set(ans)) == k:
            return ans
    raise AssertionError


def rank(columns):
    rows = {}
    for col in columns:
        v = {j: x % P for j, x in col.items() if x % P}
        while v:
            i = min(v)
            if i not in rows:
                c = pow(v[i], -1, P)
                rows[i] = {j: x*c % P for j, x in v.items()}
                break
            c = v[i]
            for j, x in rows[i].items():
                v[j] = (v.get(j, 0) - c*x) % P
                if not v[j]:
                    del v[j]
    return len(rows)


def test(k, eps, p, j, rs):
    # In a fixed power residue of x, use t=x^m and the y-exponent
    # as basis index. The target block for r is divided by the span
    # of all multiples of G_{r,y} and t^(1-eps) G_{r,t}.
    deg = j+p
    ideal = []
    for r in rs:
        for b in range(deg-(k-2)+1):
            ideal.append({(r, b+i-1): i*pow(r, k-1-i, P) for i in range(1,k)})
        for b in range(deg-(k-1-eps)+1):
            ideal.append({(r, b+i): (k-1-i)*pow(r, k-1-i, P) for i in range(k-1)})
    cols = []
    for i in range(j+1):
        if i <= k-2 and j-i <= k-1-eps:
            cols.append({(r, i+v): comb(p,v)*pow(-r,p-v,P) for r in rs for v in range(p+1)})
    ri = rank(ideal)
    assert rank(ideal+cols) - ri == len(cols)
    assert len(rs)*(deg+1) > ri
    # Test when using just the first target does not suffice.
    return rank([{i: c for (r, i), c in col.items() if r == rs[0]} for col in ideal+cols]) - ri//k < len(cols)


if __name__ == '__main__':
    tests, missed = 0, 0
    for k in range(3, 15):
        rs = roots(k)
        for eps in (0, 1):
            for p in range(0, 2*k-4-eps):
                for j in range(2*k-4-eps-p):
                    missed += test(k, eps, p, j, rs)
                    tests += 1
    assert missed
    print(f'PASS: {tests} simultaneous quotient rank checks for k=3..14 over F_{P}.')
    print(f'Retaining a single deletion loses injectivity in {missed} checks.')
