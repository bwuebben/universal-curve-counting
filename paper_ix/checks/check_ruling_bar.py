"""Run with Python 3 and SymPy 1.14.0. Bar matrices and connecting homomorphisms."""
from itertools import product, permutations
from math import comb, gcd, prod, factorial
from sympy import Matrix, zeros, ZZ
from sympy.matrices.normalforms import smith_normal_form


def blocks(word):
    if not any(word):
        yield ()
        return
    for head in product(*(range(t+1) for t in word)):
        if any(head):
            rest = tuple(t-h for t, h in zip(word, head))
            for sub in blocks(rest):
                yield (head,) + sub


def test(word):
    n = sum(word)
    bases = [[] for _ in range(n+1)]
    for part in blocks(word):
        bases[len(part)].append(part)
    prev = zeros(0, 1)
    for r in range(2, n+1):
        mat = zeros(len(bases[r-1]), len(bases[r]))
        for j, b in enumerate(bases[r]):
            for i in range(r-1):
                m = tuple(a+c for a, c in zip(b[i], b[i+1]))
                row = bases[r-1].index(b[:i]+(m,)+b[i+2:])
                mat[row, j] += (-1)**i * prod(comb(t, a) for t,a in zip(m, b[i]))
        assert (prev*mat).is_zero_matrix
        d = smith_normal_form(mat, domain=ZZ).diagonal()
        assert sum(bool(x) for x in d) == len(bases[r-1])-prev.rank()
        assert all(abs(int(x)) in (0,1,2,3,5,6,7,10,14,15,21,30) for x in d)
        if r == 2:
            expected = gcd(*(comb(n,a) for a in range(1,n))) if len(word)==1 else 1
            assert abs(d[0]) == expected
        prev = mat
    assert prev.cols-prev.rank() == (max(word)==1)


def shapes(n, minimum=1):
    if not n:
        yield ()
    for i in range(minimum,n+1):
        for t in shapes(n-i,i):
            yield (i,)+t


words = [(n,) for n in range(2,8)]
words += [w for n in range(2,6) for w in shapes(n) if len(w)>1 and n+len(w)<=8]
for w in words:
    test(w)
print("integral bar matrices, d^2, ranks, Smith factors:", len(words), "histograms")
for p in (2,3,5,7):
    for a in range(1,4):
        n, l = p**a, p**(a-1)
        assert comb(n,l)%p == 0 and (comb(n,l)//p)%p != 0
        if a>1:
            assert (factorial(n)//(factorial(l)**p*factorial(p)))%p != 0
        assert all(comb(n,i)%p==0 for i in range(1,n))
print("Bockstein and unordered blocks, p=2,3,5,7 through p^3")
