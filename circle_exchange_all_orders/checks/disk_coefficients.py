"""Finite exact checks of the disk formula, independent of the transfer matrices."""
from collections import Counter
from fractions import Fraction


def multiply(left, right):
    return [sum(left[i] * right[n - i] for i in range(n + 1))
            for n in range(len(left))]


def euler(weight, exponent, c, bound):
    """Taylor coefficients of (1 - c*w*y^e)/(1 - w*y^e)."""
    values = [Fraction(0)] * (bound + 1)
    if exponent == 0:
        values[0] = (1 - c * weight) / (1 - weight)
        return values
    values[0] = 1 if exponent > 0 else c
    step = abs(exponent)
    for power in range(step, bound + 1, step):
        values[power] = (1 - c if exponent > 0 else c - 1) * weight ** (power // exponent)
    return values


def fillings(boxes, bound, current, pos=0, degree=0):
    if pos == len(boxes):
        yield degree, current
        return
    i, j = boxes[pos]
    lower = max(current.get((i - 1, j), 0), current.get((i, j - 1), 0))
    for height in range(lower, bound - degree + 1):
        current[i, j] = height
        yield from fillings(boxes, bound, current, pos + 1, degree + height)
    current.pop((i, j), None)


def character(filling):
    """Expand the differences (p^k - 1)/(1-p) before applying the Euler."""
    terms = Counter()

    def add(y_degree, s_degree, power, sign):
        for k in range(min(power, 0), max(power, 0)):
            terms[y_degree, s_degree, k] += sign if power < 0 else -sign

    for (i, j), height in filling.items():
        add(j - i, -j, -height, 1)
        for (a, b), other in filling.items():
            content = j - i - b + a
            add(content, b - j, other - height, -1)
            add(content + 1, b - j, other - height, 1)
    return terms


def coefficients(shape, s, c, bound):
    p = s * c
    boxes = [(i, j) for j, length in enumerate(shape) for i in range(length)]
    hooks = [Fraction(1)] + [Fraction(0)] * bound
    for i, j in boxes:
        leg = sum(length > i for length in shape[j + 1:])
        hook = shape[j] - i + leg
        factor = [Fraction(1)] + [Fraction(0)] * bound
        for k in range(1, bound // hook + 1):
            factor[k * hook] = (factor[(k - 1) * hook] * s ** (-leg)
                                * (1 - c * p ** (k - 1)) / (1 - p ** k))
        hooks = multiply(hooks, factor)

    answer = [[Fraction(0)] * (bound + 1) for _ in range(bound + 1)]
    for size, filling in fillings(boxes, bound, {}):
        term = hooks
        for (y_degree, s_degree, p_degree), multiplicity in character(filling).items():
            if multiplicity == 0:
                continue
            weight = s ** s_degree * p ** p_degree
            if multiplicity > 0:
                factor = euler(weight, y_degree, c, bound)
            else:
                factor = euler(c * weight, y_degree, 1 / c, bound)
            for _ in range(abs(multiplicity)):
                term = multiply(term, factor)
        for k, value in enumerate(term):
            answer[size][k] += value / c ** size
    return answer


if __name__ == '__main__':
    bound = 5
    checks = 0
    for s, c in [(Fraction(2), Fraction(3)), (Fraction(5, 3), Fraction(7, 2))]:
        for shape in [(1,), (2,), (1, 1), (2, 1), (2, 2), (3, 1)]:
            left = coefficients(shape, s, c, bound)
            right = coefficients(shape, c, s, bound)
            for n in range(bound + 1):
                for k in range(bound + 1):
                    assert left[n][k] == right[k][n], (s, c, shape, n, k)
                    checks += 1
    print(f'{checks} exact disk coefficients agree.')
