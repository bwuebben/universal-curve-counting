"""Compare 8 UHU* with 8 H - 16 sigma.G on the traceless adjoint fields."""
from collections import defaultdict
from math import prod
from pathlib import Path
from runpy import run_path

root = Path(__file__).resolve().parent
w = run_path(str(root/"check_ward.py"))
N = w["N"]
adj = [4,28,44]  # B, Y_1, Y_2 begin at first traceless quaternion
ferm = [4,16,40,56,68,88]  # lambda, psi, gamma_1, gamma_2, eta_1, eta_2
bos_sign = {i:-1 for i in range(1,4)}
for start in adj:
    for j in range(12):
        bos_sign[start+j] = w["bar"](j%4) if start == 4 else 1
bos_sign.update({N+i:s for i,s in list(bos_sign.items())})
flip = {}
for a,b in ((4,16),(40,68),(56,88)):
    for j in range(12):
        sign = w["bar"](j%4) if a == 4 else -1
        flip[a+j] = (b+j,sign)
        flip[b+j] = (a+j,sign)
assert len(flip) == 72 and len(bos_sign) == 78


def charges():
    # sigma.G_sigma vanishes identically. K_{ji} is read from K e_i.
    result = defaultdict(int)
    for a in (1,2,3):
        for j in range(12):
            for target, coeff in w["generator"](a,j+4):
                k = target-4
                for start in adj:
                    result[(),(a,start+j,N+start+k)] += coeff
                if j < k:
                    for start in ferm:
                        result[(start+j,start+k),(a,)] += coeff
    return result


def hamiltonian(s, conjugate):
    op = w["operator"]()
    for i, terms in enumerate(w["supercharge"](s)):
        if i not in flip:
            continue
        for monomial, coeff in terms.items():
            if not all(k in bos_sign for k in monomial):
                continue
            row = i
            if conjugate:
                row,sign = flip[i]
                coeff *= sign*prod(bos_sign[k] for k in monomial)
            op[row][monomial] += coeff
    out = defaultdict(int)
    w["anticommutator"](out,op,op)
    return w["nonzero"](out)


if __name__ == "__main__":
    h = hamiltonian(0,False)
    expected = defaultdict(int,h)
    for idx, coeff in charges().items():
        expected[idx] -= 16*coeff
    for s in range(4):
        assert hamiltonian(s,False) == h
        transformed = hamiltonian(s,True)
        assert transformed == w["nonzero"](expected)
    print(f"Four traceless squares, {len(h)} terms each, satisfy U H U* = H - 2 sigma.G.")
    print(f"All {len(charges())} orbital and Clifford terms of sigma.G verified.")
