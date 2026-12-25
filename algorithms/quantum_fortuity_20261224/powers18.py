"""Independent rational checks of the one-flavour identities for arbitrary colour."""

from fractions import Fraction
from functools import cache
from math import prod
from itertools import product

from cayley import collect
from fermat import action, tree


def choose(x, r):
    return prod((x - j) / (j + 1) for j in range(r))


def rising(x, r):
    return prod(x + j for j in range(r))


def solution(a, u, c):
    """Values on Tr(X^i A X^j A) annihilating the variations of three A's."""

    @cache
    def odd(n):
        if n % 2 == 0:
            return 0
        if n == 1:
            return c
        return Fraction(n - 2, n + 6) * a * odd(n - 2)

    @cache
    def trace(i, j):
        if i < j:
            return -trace(j, i)
        if i == j:
            return 0
        if i == 1:
            return u
        return a * trace(i - 2, j) + (i - 2 - 2 * j) * odd(i + j - 2)

    return trace


def test():
    for a, u, c in ((1, 1, 0), (1, 0, 1), (Fraction(2, 7), -3, 5)):
        t = solution(a, u, c)
        for i, j in product(range(36), repeat=2):
            assert t(i, j) == -t(j, i)
            m = i + j
            r = (m - 1) // 2
            b = (
                0
                if m % 2 == 0
                else Fraction(105, m * (m + 2) * (m + 4) * (m + 6)) * c * a**r
            )
            assert t(i + 2, j) - a * t(i, j) == (i - 2 * j) * b
        assert t(2, 1) == -a * u - 2 * c
        for i, j, k in product(range(14), repeat=3):
            assert (
                sum(
                    t(x + y + 2, z) - a * t(x + y, z)
                    for x, y, z in ((i, j, k), (j, k, i), (k, i, j))
                )
                == 0
            )
        for r in range(1, 33):
            b = Fraction(7, 4) * (1 - Fraction(15, (2 * r + 3) * (2 * r + 5)))
            assert t(2 * r + 1, 0) == a**r * u + b * a ** (r - 1) * c
    # Cross-check the signs in the actual trace convention on noncommuting words.
    for i, j, k in product(range(6), repeat=3):
        w = collect([(1, "X" * i + "A" + "X" * j + "A" + "X" * k + "A")])
        for n in (4, 5):
            terms = []
            for x, y, z in ((i, j, k), (j, k, i), (k, i, j)):
                terms.extend(
                    [
                        (1, "X" * (x + y + 2) + "A" + "X" * z + "A"),
                        (Fraction(-1, n), "XX " + "X" * (x + y) + "A" + "X" * z + "A"),
                    ]
                )
            assert action(w, n, tree) == collect(terms)
    for q in range(1, 65):
        for parity in (0, 1):
            n = 2 * q + parity
            x = Fraction(n, 2)
            a = sum((-1) ** r * choose(x, r) for r in range(q + 1))
            b = sum(
                (-1) ** r
                * choose(x, r)
                * Fraction(7, 4)
                * (1 - Fraction(15, (2 * (q - r) + 3) * (2 * (q - r) + 5)))
                for r in range(q + 1)
            )
            assert a == (-1) ** q * choose(x - 1, q)
            numerator = (
                rising(3, q - 1)
                if parity == 0
                else rising(Fraction(7, 2), q - 1)
                * rising(Fraction(3, 2), q - 1)
                / Fraction(rising(1, q - 1))
            )
            assert b == (-1) ** (q - 1) * numerator / rising(Fraction(9, 2), q - 1)
            assert (2 * a / b - 1) / n == (
                -Fraction(9 * q + 5, 7 * q * n) if parity else -Fraction(1, n)
            )
    print("Trace recurrences and the two finite sums agree through q=64.")


if __name__ == "__main__":
    test()
