"""Run python3 check_smoothing.py. Test the parameter action for three lines over Q by a block rank.

For two homogeneous pieces of the full cube, calculate the dimension of
the space of pairs (d x, t^a x + d y) modulo the sum of the ranks of
the two differentials. This is the rank on cohomology. The bound on
homogeneous degrees is a finite test here. See the proof for the bound.
"""
from check_components import piece, rank, add


def multiply(source, exponent, single):
    v = {source: 1}
    for _ in range(exponent):
        w = {}
        for (subset, a, form), b in v.items():
            for i, c in enumerate((1, 0, 0) if single else (1, 1, -1)):
                m = tuple(u+(j == i) for j, u in enumerate(a))
                if c and not all(m[j] for j in subset):
                    add(w, {(subset, m, form): b*c}, 1)
        v = w
    return v


def block(first, last, p, exponent, single):
    _, terms, diff = first
    _, other, delta = last
    upper = [key for key in terms if terms[key] == p]
    lower = [delta[key] for key in other if other[key] == p-1]
    cols = []
    for key in upper:
        v = multiply(key, exponent, single)
        assert all(other[out] == p for out in v)
        check = {}
        for out, c in v.items():
            add(check, delta[out], c)
        for out, c in diff[key].items():
            add(check, multiply(out, exponent, single), -c)
        assert not check
        # The two degrees are different for positive exponent.
        assert v.keys().isdisjoint(diff[key])
        v.update(diff[key])
        cols.append(v)
    return rank(cols+lower)-rank(lower)-rank(diff[key] for key in upper)


def partition(data, p, single):
    ranks = [sum(item[0][p] for item in data)]
    for e in range(1, len(data)):
        ranks.append(sum(block(first, last, p, e, single)
                         for first, last in zip(data, data[e:])
                         if first[0][p] and last[0][p]))
        if not ranks[-1]:
            break
    assert ranks[-1] == 0
    ranks.append(0)
    return tuple(j for j in range(len(ranks)-2, 0, -1)
                 for _ in range(ranks[j-1]-2*ranks[j]+ranks[j+1]))


if __name__ == '__main__':
    for n in range(2, 9):
        data = [piece(n, [(1, 0), (0, 1), (1, 1)], d, matrices=True) for d in range(3*n+3)]
        h = [partition(data, p, False) for p in (0, 1)]
        assert h == [(n+1, n, n, 1), tuple(j for j in (n-1, n-1, n-2) if j > 0)]
        assert partition(data, 0, True) != h[0]
        print(f'n={n}: t on H^0 {h[0]}, H^1 {h[1]}')
    print('PASS: full cubical matrices give the predicted Jordan lengths. The single-coordinate control differs in all seven lengths.')
