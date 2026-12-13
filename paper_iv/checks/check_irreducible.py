"""Local standard bases for the two germs and a higher-order control.
Run sage -python check_irreducible.py. All calculations are at the origin
over the cyclotomic field, with the ordinary local degree order ds.
"""
from sage.all import cyclotomic_polynomial, singular


def run(k, m):
    root = str(cyclotomic_polynomial(k)).replace('x', 'a')
    program = [f'ring local{k}m{m}=(0,a),(x,y),ds;', f'minpoly={root};']
    h = m*(k-1)-2
    for offset in (None, 0, 1):
        order = 0 if offset is None else h+offset
        shift = f'-x^{order}' if order else ''
        sheets = [f'(y-x^{m}{shift})'] + [f'(y-a^{i}*x^{m})' for i in range(1, k)]
        tag = str(order)
        f = 'f'+tag
        program += [
            f'poly {f}='+'*'.join(sheets)+';',
            f'ideal j{tag}=diff({f},x),diff({f},y);',
            f'vdim(std(j{tag})); vdim(std(j{tag}+ideal({f})));',
        ]
        for i, sheet in enumerate(sheets):
            g, j = f'g{tag}z{i}', f'b{tag}z{i}'
            remaining = sheets[:i] + sheets[i+1:]
            program += [
                f'poly {g}=' + '*'.join(remaining) + ';',
                f'ideal {j}=std(ideal({g},diff({g},x),diff({g},y)));',
                f'vdim({j});',
                f'int p{g}=0;',
                f'while (reduce({sheet}^p{g},{j})!=0) {{p{g}++;}}',
                f'p{g}; kill p{g};'
            ]
    result = list(map(int, singular.eval('\n'.join(program)).split()))
    out = []
    for offset in (None, 0, 1):
        mu, tau, *rest = result[:2+2*k]
        result = result[2+2*k:]
        assert mu == (m*k-1)*(k-1) and tau == mu-int(offset == 0)
        assert set(rest[::2]) == {(m*(k-1)-1)*(k-2)}
        assert max(rest[1::2]) <= 2*k-4
        out.append((tau, max(rest[1::2])))
    assert not result
    print(f'k={k} m={m} h={h}: Tjurina (original, moved, control) {tuple(x for x,p in out)}; max nilpotence {tuple(p for x,p in out)}')


if __name__ == '__main__':
    for k in range(3, 10):
        for m in (3, 4):
            run(k, m)
    print('PASS: 42 local Jacobian calculations and all 252 single-deletion restrictions. A one-order later perturbation loses the drop.')
