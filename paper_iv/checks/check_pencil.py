"""Test recovery of the pencil of relations on the original subunion cube in four variables.
Run python3 check_pencil.py. Rational sparse row reduction.
"""
from check_components import piece, monomials, add, rank
from fractions import Fraction


def reduce_column(rows, v, witness=None):
    v = v.copy()
    while v:
        i = min(v)
        if i not in rows:
            break
        c = -v[i]
        add(v, rows[i][0], c)
        if witness is not None:
            add(witness, rows[i][1], c)
    return v


def eliminate(columns):
    rows, kernel = {}, []
    for name, col in columns:
        rep = {name: 1}
        v = reduce_column(rows, col, rep)
        if not v:
            kernel.append(rep)
            continue
        first = min(v)
        rows[first] = tuple({j: Fraction(a, v[first]) for j, a in w.items()} for w in (v, rep))
    return rows, kernel


def project(rows, v):
    remainder = {}
    v = reduce_column(rows, v)
    while v:
        i = min(v)
        remainder[i] = v.pop(i)
        v = reduce_column(rows, v)
    return remainder


def multiply(v, power):
    out = {}
    for (subset, a, form), b in v.items():
        m = tuple(i+j for i, j in zip(a, power))
        if not all(m[i] for i in subset):
            out[subset, m, form] = b
    return out


def test(t):
    vs = [(1,0), (0,1), (1,1), (1,t)]
    # k=4, n=3. Use all homogeneous pieces through degree 15.
    pieces = [piece(3, vs, d, matrices=True) for d in range(16)]
    images, cycles = {}, {}
    for d, (h, terms, diff) in enumerate(pieces):
        images[d], _ = eliminate((key, diff[key]) for key in terms if terms[key] == 0)
        if h[1]:
            _, basis = eliminate((key, diff[key]) for key in terms if terms[key] == 1)
            cols = [project(images[d], v) for v in basis]
            assert rank(cols) == h[1]
            cycles[d] = [v for v in cols if v]
    assert max(cycles)+3 < len(pieces)
    for j in range(4):
        def action(power):
            return {(d, i, m): b for d, reps in cycles.items() for i, v in enumerate(reps)
                    for m, b in project(images[d+j], multiply(v, power)).items()}
        cols = {p: action(p) for p in monomials(j, 4)}
        _, ker = eliminate(cols.items())
        if j < 3:
            assert not ker
            continue
        assert len(ker) == 2
        for coord in range(2):
            v = {}
            for i, direction in enumerate(vs):
                add(v, cols[tuple(int(i != r) for r in range(4))], direction[coord])
            assert not v
        wrong = {}
        for i, c in enumerate([0, 1, 1, t+1]):
            add(wrong, cols[tuple(int(i != r) for r in range(4))], c)
        assert wrong
    return sum(h[1] for h, _, _ in pieces)


if __name__ == '__main__':
    for t in (2,3,5,7):
        length = test(t)
        assert length == 77
        print(f'k=4, n=3, slope {t}: h^1={length}, annihilator dimensions in degrees 0..3 = 0,0,0,2; both rows recovered.')
    print('PASS: changing one slope by one fails the corresponding relation for each module.')
