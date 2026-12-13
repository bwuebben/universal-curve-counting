"""Check the tensor, braiding and associativity signs modulo two."""
from itertools import product


def defects(sign):
    left = right = braid = assoc = 0
    for i, j, r, s in product(range(2), repeat=4):
        m = sign(i, j, r, s)
        left += (r + sign(i+1, j, r, s) - (m+r+s)) % 2
        right += (i+r+s + sign(i, j+1, r, s) - (m+i+r+s)) % 2
        braid += ((i+r)*(j+s) + sign(j, i, s, r) - (m+i*j+r*s)) % 2
        for k, t in product(range(2), repeat=2):
            assoc += (m + sign(i+j, k, r+s, t)
                      - sign(j, k, s, t) - sign(i, j+k, r, s+t)) % 2
    return left, right, braid, assoc


correct = defects(lambda i, j, r, s: i*s)
control = defects(lambda i, j, r, s: j*r)
assert correct == (0, 0, 0, 0)
assert control == (8, 8, 0, 0)
print('Defects (first differential, second differential, braiding, associativity)')
print('i*s', correct)
print('j*r', control)
