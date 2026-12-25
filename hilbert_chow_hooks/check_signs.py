"""Compare adjacent interchanges, inversions, and the cycle trace in (3)."""
from itertools import permutations, product


def by_swaps(p, degrees, k, a):
    ids = list(range(len(p)))
    sign = 1
    for i, want in enumerate(p):
        j = ids.index(want)
        while j > i:
            l, r = ids[j-1:j+1]
            sign *= (-1)**(k-1 + k*a + degrees[l]*degrees[r])
            ids[j-1:j+1] = [r, l]
            j -= 1
    return sign


assert by_swaps([2, 1, 0], (1, 1, 0), 1, 0) == -1
count = 0
for n in range(1, 6):
    for p in permutations(range(n)):
        pairs = [(i, j) for i in range(n) for j in range(i+1, n) if p[i] > p[j]]
        for deg, k, a in product(product(range(2), repeat=n), [1, 2], [0, 1]):
            exponent = sum(k-1 + k*a + deg[p[i]]*deg[p[j]] for i, j in pairs)
            assert by_swaps(p, deg, k, a) == (-1)**exponent
            count += 1
    for d, k, a in product(range(2), [1, 2], [0, 1]):
        rotation = list(range(1, n)) + [0]
        signed_trace = by_swaps(rotation, [d]*n, k, a) * (-1)**(n*(k-1))
        assert signed_trace == (-1)**(k-1 + (n-1)*(k*a + d))
print(count, "permutation checks and 40 signed cycles passed")
