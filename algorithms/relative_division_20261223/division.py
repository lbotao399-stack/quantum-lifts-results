"""Positive orders one and two on the corrected domain of the identity map."""

from flint import fmpq_mat


def orders(q0, q1, q2):
    """Rational matrices of Q on the corrected domain, in fixed regular frames."""
    a, b, c = [fmpq_mat(x) for x in (q0, q1, q2)]
    m, n = a.nrows(), a.ncols()
    if not all((v.nrows(), v.ncols()) == (m, n) for v in (b, c)):
        raise ValueError("incompatible frames")
    matrix = fmpq_mat(3 * m, 3 * n)
    for i in range(3):
        for j in range(i + 1):
            piece = (a, b, c)[i - j]
            for row in range(m):
                for col in range(n):
                    matrix[m * i + row, n * j + col] = piece[row, col]
    b0 = a.rank()
    b1 = fmpq_mat(
        2 * m, 2 * n, [matrix[i, j] for i in range(2 * m) for j in range(2 * n)]
    ).rank()
    b2 = matrix.rank()
    simple, double = b1 - 2 * b0, b2 - 2 * b1 + b0
    if min(simple, double) < 0 or b0 + simple + double > min(m, n):
        raise ArithmeticError("invalid rank increments")
    return (b0, b1, b2), (simple, double)
