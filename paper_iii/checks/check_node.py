"""python3 check_node.py
Sum the full surface fixed point formula, without hook cancellations.
The negative control changes only the conormal character.
"""
from fractions import Fraction as Q
from math import prod


def partitions(n, bound):
    if n == 0:
        yield ()
    for width in range(1, min(n, bound) + 1):
        for tail in partitions(n - width, width):
            yield (width,) + tail


def verify(a, b, kappa, limit=12):
    def phi(w):
        return (1 - kappa*w)/(1 - w)

    def contribution(partition, conormal):
        result = Q(1)
        for j, row in enumerate(partition):
            for i in range(row):
                arm = row - 1 - i
                leg = sum(r > i for r in partition[j+1:])
                result *= phi(a**(arm+1)*b**(-leg))*phi(b**(leg+1)*a**(-arm))
                w = conormal*a**(-i)*b**(-j)
                result *= (1-w)/(1-kappa*w)
        return result

    def line(z, n):
        return prod(phi(z**i) for i in range(1, n+1))

    p = a*b
    node = [1, -(1-kappa**2*p)/(1-kappa*p), kappa]
    fails = []
    diagrams = 0
    for n in range(limit+1):
        shapes = list(partitions(n, n))
        diagrams += len(shapes)
        expected = sum(term*line(a, i)*line(b, n-d-i)
                       for d, term in enumerate(node) for i in range(n-d+1))
        assert sum(contribution(s, p) for s in shapes) == expected
        if sum(contribution(s, p**2) for s in shapes) != expected:
            fails.append(n)
    assert fails == list(range(1, limit+1))
    print('PASS a', a, 'b', b, 'kappa', kappa, 'n 0..', limit,
          'diagrams', diagrams, 'wrong conormal fails', len(fails))


for point in [('2', '3', '5/7'), ('-2', '3/5', '-7/3'), ('2/11', '-3/7', '13/17')]:
    verify(*map(Q, point))
