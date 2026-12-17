"""Independent graph-intersection calculation for compact continuation.
Run with python3 -B. No packages or project code are imported.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial


def choose(x, q):
    value = F(1)
    for i in range(q):
        value *= F(x-i)/(i+1)
    return value


def coeff(b, a, marks, edges):
    # a=None is the complex family. Otherwise conjugate the second line.
    if a is None:
        return {(0, 0): 1, (0, 1): -F(1, 2), (1, 0): F(b, 2)}.get((marks, edges), 0)
    q, odd = divmod(edges, 2)
    if not marks:
        return 0 if odd else choose(F(1, 2), q)*F(-1, 4)**q
    return (F(b, 4) if odd else a)*choose(-F(1, 2), q)*F(-1, 4)**q


@lru_cache(None)
def attach(b, state, marked, count):
    # Each old component is (size, saturated). A tree needs one mark.
    # A loop supplies its own Euler factor. An extra constraint vanishes.
    @lru_cache(None)
    def step(old, size, used, left):
        if not left:
            return {tuple(sorted(old+((size, used),))): 1}
        out = defaultdict(int)
        if not used and size > 1:
            # Hit an earlier point in the same component.
            for key, value in step(old, size, 1, left-1).items():
                out[key] += (size-1)*(-2*b)*value
        for i, (n, flag) in enumerate(old):
            if used and flag:
                continue
            for key, value in step(old[:i]+old[i+1:], size+n, used+flag, left-1).items():
                out[key] += n*value
        return out
    return step(state, 1, marked, count)


def intersections(g, a, upto=8):
    b = g-1
    states = {(): 1}
    for i in range(1, upto+1):
        result = defaultdict(F)
        for state, value in states.items():
            available = sum(1-flag for n, flag in state)+1
            for marked in (0, 1):
                for e in range(available+1-marked):
                    weight = value*coeff(b, a, marked, e)
                    if not weight:
                        continue
                    for target, mult in attach(b, state, marked, e).items():
                        result[target] += weight*mult
        states = result
        if i % 2 == 0:
            integral = sum(x for st, x in states.items() if all(flag for _, flag in st))
            sign = 1 if a is None else (-1)**(i//2)
            yield sign*F(4**g, factorial(i))*integral


def formula(g, a, r):
    factor = F(4)**(g-r)
    if a is None:
        return factor*comb(g-1, 2*r)
    return (-1)**r * factor * sum(
        choose(r-g+a, j)*choose(r-g-a, 2*r-j)*(-1)**j for j in range(2*r+1))


if __name__ == "__main__":
    for g in range(2, 7):
        for a in (None, 0, 1, 2, 3, 6):
            got = list(intersections(g, a))
            assert got == [formula(g, a, r) for r in range(1, 5)], (g, a, got)
            if g == 3 and a in (None, 2):
                print("genus 3, a =", a, ":", *(str(x) for x in got))
    print("20 complex and 100 split graph calculations agree with coefficient extraction.")
