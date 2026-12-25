"""Independent checks of (10) and the dimension in (16) at g=2, a=1.

Run with uv run --no-project --with sympy python -B check_three.py.
The specialization at s=1 is performed only after cancellation.
"""
import sympy as sy

b1, b2, c0, c1, s = sy.symbols("b1 b2 C0 C1 s")
X = sy.Matrix([[0, 0, c0], [1, 0, c1], [0, 1, 0]])
Y = b1 * X + b2 * (X**2 - sy.eye(3) * 2 * c1 / 3)
zero = {c0: 0, c1: 0}
conormal = sy.Matrix([(Y**3).trace() / 3, (Y**2).trace() / 2]).jacobian([c0, c1]).subs(zero)
assert conormal == sy.Matrix([[b1**3, 0], [3*b1*b2, b1**2]])
unit = sy.eye(3)[:, 0]
frame = sy.Matrix.hstack(unit, Y * unit, Y**2 * unit).subs(zero)
assert frame.det() == b1**3
print("Normal determinant", conormal.det(), "frame determinant", frame.det())


def P(x, t):
    return (1 + x)**4 / (x * (1 - x*t) * (1 - x/t))


def term(partition, q=s, t=s**4):
    value = sy.Integer(1)
    for row, width in enumerate(partition):
        for col in range(width):
            i = width - col - 1
            j = sum(other > col for other in partition[row+1:])
            x = q**(i+j+1) * t**(i-j)
            value *= P(x, t) * q**(j-i) * t**(-1-i-j)
    return value


z1 = term([1])
z2 = term([2]) + term([1, 1])
z3 = term([3]) + term([2, 1]) + term([1, 1, 1])
adams3 = term([1], s**3, s**12)
omega3 = sy.cancel((z3 - z2 * z1 + (z1**3 - adams3)/3) / P(s, s**4))
assert omega3.subs(s, 1) == 429
print("Unmarked rank-three dimension at g=2, a=1:", omega3.subs(s, 1))
