"""Direct finite tests of the leading primary bounds and chiral two-point coefficients."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, factorial, prod

from flint import fmpz_mat


def parity(row):
    return (-1) ** sum(x > y for j, x in enumerate(row) for y in row[j + 1 :])


def finite_tensors():
    # Multiply by the character of the primitive exterior power via the type C alternant.
    count = 0
    for m in range(3, 9):
        middle = Counter()
        for size, sign in ((m, 1), (m - 2, -1)):
            for subset in combinations(range(2 * m), size):
                weight = tuple(
                    int(j in subset) - int(j + m in subset) for j in range(m)
                )
                middle[weight] += sign
        assert sum(middle.values()) == comb(2 * m, m) - comb(2 * m, m - 2)
        rho = tuple(range(m, 0, -1))
        for p in range(1, 11):
            tops = Counter()
            for step, c in middle.items():
                a = tuple(p + u + v for u, v in zip(rho, step, strict=True))
                assert min(a) > 0
                if len(set(a)) != m:
                    continue
                w = tuple(
                    x - y for x, y in zip(sorted(a, reverse=True), rho, strict=True)
                )
                if len(set(w)) == 1:
                    tops[w[0]] += parity(tuple(-x for x in a)) * c
            assert +tops == {p - 1: 1, p + 1: 1} and not -tops
            n = m + 2
            # Test the actual consecutive roots in the mode commutator bound.
            roots = list(range(-p, n - 1 + p))
            assert len(roots) == n - 1 + 2 * p >= n
            assert roots == [n - 2 - j for j in roots[::-1]]

            # Binomial(j,degree), including negative j, is polynomial in the mode.
            def polynomial(j, degree):
                return prod(j - i for i in range(degree)) // factorial(degree)

            assert (
                fmpz_mat([[polynomial(j, r) for r in range(n)] for j in roots]).rank()
                == n
            )
            count += 1
    print("Rectangular tensor and mode checks", count)


def determinants(m):
    # Determinant in commuting positive-half meson modes.
    v = Counter()
    for w in permutations(range(m)):
        a = tuple(sorted(tuple(sorted((i, j))) for i, j in enumerate(w)))
        v[a] += parity(w)
    return v


def value(n, p):
    m = n - 2
    a = determinants(m)
    cols = {(): 1}
    for _ in range(p):
        out = Counter()
        for x, c in cols.items():
            for y, q in a.items():
                out[tuple(sorted(x + y))] += c * q
        cols = {k: v for k, v in out.items() if v}
    # Commute the mode +1 of the opposite diagonal current to the right.
    # A single contraction is central. Two different factors contribute the nested bracket.
    for i in range(m):
        for _ in range(p):
            out = Counter()
            for word, c in cols.items():
                for j, term in enumerate(word):
                    if term == (i, i):
                        out[word[:j] + word[j + 1 :]] += 2 * n * c
                    if i not in term:
                        continue
                    for k in range(j + 1, len(word)):
                        if i not in word[k]:
                            continue
                        left = term[0] + term[1] - i
                        right = word[k][0] + word[k][1] - i
                        key = tuple(sorted((left, right)))
                        rem = word[:j] + word[j + 1 : k] + word[k + 1 :]
                        out[tuple(sorted(rem + (key,)))] += (
                            2 * term.count(i) * word[k].count(i) * c
                        )
            cols = {k: v for k, v in out.items() if v}
        assert all(i not in edge for w in cols for edge in w)
    assert list(cols) == [()]
    return cols[()]


def norm():
    for p in range(1, 13):
        matrix = fmpz_mat(
            [
                [
                    (-1) ** i * factorial(i + j + 1) // (factorial(i) * factorial(j))
                    for j in range(p)
                ]
                for i in range(p)
            ]
        )
        assert (-1) ** (p * (p - 1) // 2) * matrix.det() == factorial(p)
    print("Signed fermion determinants for p from 1 to 12")
    for n, cap in ((5, 5), (6, 3), (7, 2), (8, 1)):
        m = n - 2
        for p in range(1, cap + 1):
            ward = value(n, p)
            ratio = Fraction(ward, 2 ** (m * p) * factorial(p) ** m)
            assert ratio == prod(
                factorial(n + 2 * j) // factorial(2 + 2 * j) for j in range(p)
            )
            normalized = factorial(p) * ratio * Fraction(2, factorial(n)) ** p
            if p == 2:
                assert normalized == Fraction((n + 1) * (n + 2), 6)
            print(
                "SO",
                n,
                "p",
                p,
                "current contraction",
                ward,
                "pairing ratio",
                normalized,
                flush=True,
            )


def check():
    finite_tensors()
    norm()


if __name__ == "__main__":
    check()
