"""Primary coefficients, positive current modes and differentiated four-point functions."""

from fractions import Fraction
from math import comb, factorial
from flint import fmpq_mat


def differentiate(n, i, j):
    # (dz^i/i!)(dw^j/j!)(z-w)^(-n) at z-w=1
    return (-1) ** i * comb(n + j - 1, j) * comb(n + i + j - 1, i)


def check(n, k):
    # Slots in a row run from zero derivatives on the baryon up to k.
    coeff = [
        Fraction(
            (-1) ** (k - j) * factorial(n + k - 1) * factorial(n - 1),
            factorial(n + j - 1) * factorial(n + k - j - 1),
        )
        for j in range(k + 1)
    ]
    assert coeff[k] == 1
    for j in range(k):
        assert (n + j) * coeff[j + 1] + (n + k - 1 - j) * coeff[j] == 0
    # Positive current of mode one, and the ordinary derivative from k-1.
    ward = [[n * ((i + 1 == j) - (i == j)) for j in range(k + 1)] for i in range(k)]
    assert all(sum(row) == 0 for row in ward)
    assert fmpq_mat(ward).rank() == k
    derivatives = [
        [(i + 1) * (j == i + 1) + (k - i) * (j == i) for j in range(k + 1)]
        for i in range(k)
    ]
    primary = [str(v) for v in coeff]
    assert fmpq_mat(derivatives + [primary]).rank() == k + 1
    # Four-point coefficient at equal separation. No adjunction used.
    z = sum(
        coeff[i] * coeff[j] * differentiate(n, i, j) * differentiate(n, k - i, k - j)
        for i in range(k + 1)
        for j in range(k + 1)
    )
    # Separately use radial translation norms for two lowest-weight modules.
    norm = sum(
        x * x * comb(n + i - 1, i) * comb(n + k - i - 1, k - i)
        for i, x in enumerate(coeff)
    )
    assert (-1) ** k * z == norm == comb(2 * n + 2 * k - 2, k)
    if k == 1:
        assert ward[0][1] * coeff[1] + ward[0][0] * coeff[0] == 2 * n
        # Dual derivative acts on the antibaryon in the opposite flavour block.
        j = ward[0][1] - ward[0][0]
        gram = fmpq_mat([[int(z), j], [-j, -2 * n * n]])
        assert gram.det() == 4 * n * n * (n + 1)
        v = fmpq_mat([[n, 1]]) * gram * fmpq_mat([[n], [-1]])
        assert (gram * fmpq_mat([[n], [-1]]))[1, 0] == 0
        assert v[0, 0] == -2 * (n + 1) * n * n
    return int(z)


def run():
    for n in (3, 4, 5, 6, 7, 8, 9, 10, 15, 20, 30, 60):
        seq = [check(n, k) for k in range(1, 25)]
        if n <= 5:
            print("Colour", n, "first signed two-point ratios", seq[:6])
    print("Positive modes, primaries and two pairings agree in", 12 * 24, "cases.")


if __name__ == "__main__":
    run()
