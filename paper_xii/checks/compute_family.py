"""Finite checks of the isotropic exterior powers. Only the standard library."""
from fractions import Fraction
from itertools import combinations
from math import comb


def extend(p, vec):
    out = {}
    for word, c in p.items():
        for i, d in vec.items():
            if i not in word:
                target = tuple(sorted(word + (i,)))
                sign = (-1)**sum(j > i for j in word)
                out[target] = out.get(target, 0) + c*d*sign
    return {w: c for w, c in out.items() if c}


def pair(v, w):
    return sum((-1)**(i % 2) * a*w.get(i ^ 1, 0) for i, a in v.items())


def choices(indices, t):
    for jj in combinations(indices, t):
        used = set(jj)
        pairs = []
        for j in jj:
            poss = [i for i in indices if i < j and i not in used]
            if not poss:
                break
            i = poss[-1]
            used.add(i)
            pairs.append((i, j))
        else:
            yield pairs


def vectors(g, k):
    # Independently check a simpler triangular basis. The unexpanded
    # paired differences are replaced by their isotropic main terms.
    for t in range(k//2+1):
        for ss in combinations(range(g), k-2*t):
            other = [i for i in range(g) if i not in ss]
            for pairs in choices(other, t):
                for mask in range(2**len(ss)):
                    v = [{2*i+((mask >> l) & 1): 1} for l, i in enumerate(ss)]
                    for i, j in pairs:
                        v.extend([{2*j: 1, 2*i: 1}, {2*j+1: 1, 2*i+1: -1}])
                    assert all(pair(a, b) == 0 for a, b in combinations(v, 2))
                    row = {(): 1}
                    for a in v:
                        row = extend(row, a)
                    yield row


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            i = max(row)
            a = row[i]
            if i not in pivots:
                pivots[i] = {j: Fraction(v, a) for j, v in row.items()}
                break
            for j, v in pivots[i].items():
                row[j] = row.get(j, 0) - a*v
                if not row[j]:
                    del row[j]
    return len(pivots)


if __name__ == "__main__":
    for g in range(2, 9):
        for k in range(1, min(6, g)+1):
            n = rank(vectors(g, k))
            assert n == comb(2*g, k)-(comb(2*g, k-2) if k>=2 else 0)
            print(f"g={g}, k={k}, independent isotropic wedges={n}")
    d = {(0, 2): 2, (1, 3): 2}
    coefficient = sum(a*extend(extend(d, {i: 1}), {j: 1}).get((0, 1, 2, 3), 0)
                      for (i, j), a in d.items())
    assert coefficient == -8
    print("Mixed evaluation", coefficient)
