"""Exact one-sided response of the uncut polynomial in PC-90940 §2."""

from fractions import Fraction
from itertools import product


def resolvent(matrices, forcing):
    """Solve (I - tensor product of matrices)x = forcing over Q."""
    indices = list(product(range(2), repeat=len(matrices)))
    rows = []
    for index, source in zip(indices, forcing):
        row = []
        for column in indices:
            coefficient = Fraction(1)
            for matrix, i, j in zip(matrices, index, column):
                coefficient *= matrix[i][j]
            row.append((index == column) - coefficient)
        rows.append(row + [source])
    for i in range(len(rows)):
        pivot = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for j in range(len(rows)):
            if i != j:
                rows[j] = [x - rows[j][i] * y for x, y in zip(rows[j], rows[i])]
    return [row[-1] for row in rows]


def oscillator(radius, frequency):
    step = Fraction(1, radius**2)
    alpha = 2 * step**2 * frequency**2
    theta = step * frequency
    matrix = [[1 - alpha, theta], [-theta, 1 - step]]
    covariance = resolvent([matrix, matrix], [2 * alpha, 0, 0, 2 * step])
    assert covariance[1] == covariance[2]
    assert covariance[0] * covariance[3] > covariance[1] ** 2
    first_lag = [a * covariance[0] + b * covariance[2] for a, b in matrix]
    return matrix, [alpha, theta], first_lag


for radius in [8, 16, 32, 64, 128, 256, 512, 1024, 2048, 65536, 1048576]:
    first, impulse1, lag1 = oscillator(radius, radius)
    second, impulse2, lag2 = oscillator(radius, 2 * radius - 1)
    forcing = [
        4 * impulse1[i] * lag1[j] * lag2[k] + 2 * lag1[i] * lag1[j] * impulse2[k]
        for i, j, k in product(range(2), repeat=3)
    ]
    gain = resolvent([first, first, second], forcing)[0]
    assert gain > 0
    print(f"R = {radius:7d}  K(1)/R = {float(gain / radius):.9f}")

