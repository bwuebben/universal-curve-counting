"""Symbolic identities for the ray kernel and its adjoint. Requires SymPy."""
from sympy import Matrix, cancel, diag, eye, symbols

C, S, rho, u = symbols('C S rho u', nonzero=True)
beta = (1 - S) / rho
g = Matrix([[1 - u, u * beta], [-rho * (C - 1), S - C * u]]) / (1 - C * u)
grading = diag(1, u)
g_hat = grading * g * grading.inv()
eta = Matrix([1, -rho])
eta_prime = Matrix([1, -C * rho])
xi = Matrix([[C - 1, beta / S]])
xi_prime = Matrix([[(C - 1) / S, beta / S]])
v = S * Matrix([-u, rho]) / (S - u)
h = Matrix([[u * (C - 1), beta]]) / (1 - C * u)
exchange = Matrix([[0, beta], [rho * (C - 1), 0]])


def verify(left, right):
    difference = (left - right).applyfunc(cancel)
    assert difference.is_zero_matrix, difference


verify(g.inv(), eye(2) + v * xi_prime)
verify(g_hat, eye(2) + eta * h)
verify(v * xi * g_hat + eta_prime * h, exchange)

form = diag(1 - C, 1 - S)
shift = diag(1, C / S)


def adjoint(matrix):
    inverted = matrix.subs({C: 1 / C, S: 1 / S, rho: 1 / rho, u: u * C / S},
                           simultaneous=True)
    return form.inv() * inverted.T * form


for left, right in [(adjoint(g_hat), g.inv()),
                    (adjoint(g), (shift * g_hat * shift.inv()).inv())]:
    verify(left.subs(S, rho ** 2), right.subs(S, rho ** 2))

print('All five rational matrix identities hold symbolically.')
