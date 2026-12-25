"""Exact polarization matrices and counts for the two-graviton images."""

from itertools import combinations
from math import comb, factorial, prod
from collections import Counter
from functools import cache

from flint import fmpz_mat


def triples(n):
    for i in range(n + 1):
        for j in range(n - i + 1):
            yield (i, j, n - i - j)


def diff(u, v):
    return tuple(a - b for a, b in zip(u, v, strict=True))


def plus(u, v):
    return tuple(a + b for a, b in zip(u, v, strict=True))


def multinomial(u):
    return factorial(sum(u)) // prod(factorial(i) for i in u)


def polar(kappa):
    # At scalar degree kappa+2 the new factors have degree 2.
    # Both weight bases are indexed by a triple of sum 2 bounded by the weight.
    totals = Counter()
    for w in triples(kappa + 4):
        small = [i for i in triples(2) if min(diff(w, i)) >= 0]
        matrix = fmpz_mat(
            [
                [
                    prod(comb(q, r) for q, r in zip(diff(w, z), x, strict=True))
                    for z in small
                ]
                for x in small
            ]
        )
        # Entries of the original expansion with multinomial coefficients,
        # after removing the scalar factor for each column.
        for i, x in enumerate(small):
            for j, z in enumerate(small):
                r = diff(diff(w, z), x)
                coefficient = 0 if min(r) < 0 else multinomial(x) * multinomial(r)
                assert coefficient * comb(kappa + 2, 2) == matrix[i, j] * multinomial(
                    diff(w, z)
                )
        det = int(matrix.det())
        assert det
        if kappa == 11 and w == (5, 5, 5):
            assert det == 11232
            print("Balanced SU(3) weight at j=78, coefficient matrix:")
            print(matrix)
            print("Determinant:", det)
        totals[len(small), det] += 1
    size = sum(n * v for (n, det), v in totals.items())
    assert size == 6 * comb(kappa + 4, 2)
    return size, sorted(totals.items())


def independent():
    # Verify that six choices of a common flavour really span the graviton square.
    first = list(triples(1))
    directions = first + [plus(u, v) for u, v in combinations(first, 2)]
    s = fmpz_mat(
        [
            [
                multinomial(x) * prod(q**i for q, i in zip(v, x, strict=True))
                for x in triples(2)
            ]
            for v in directions
        ]
    )
    assert abs(s.det()) == 8
    # Pair a translate with complements; check the exterior signs.
    for i in range(4):
        s = list(combinations(range(3), i))
        matrix = []
        for a in s:
            row = []
            for v in s:
                word = tuple(j for j in range(3) if j not in a) + v
                sign = (-1) ** sum(y > x for j, x in enumerate(word) for y in word[:j])
                row.append(sign if len(set(word)) == 3 else 0)
            matrix.append(row)
        assert abs(fmpz_mat(matrix).det()) == 1
    print("Six directions and all complementary translation pairings passed.")


def count(kappa, k):
    return comb(k + 4, 2) if k < kappa + 2 else 6 * comb(k + 2, 2)


@cache
def weights(kappa, k):
    if k < kappa + 2:
        return Counter(triples(k + 2))
    return Counter(plus(a, b) for a in triples(2) for b in triples(k))


def fixed(g, kappa, m, width):
    # Levels for one fixed excitation, summing translations of earlier degrees.
    copies = 1 if g == 3 else 2
    for shift in range(width):
        j = 40 + 12 * m + 2 * (kappa + shift)
        data = Counter()
        parts = [0] * 4
        for i in range(4):
            k = kappa + shift - i
            if k < kappa or (g != 3 and k % 2):
                continue
            parts[i] = copies * comb(3, i) * count(kappa, k)
            Y = 11 + 2 * m + k
            for a, v in weights(kappa, k).items():
                for w in combinations(range(3), i):
                    flavour = tuple(
                        6 + 2 * m + u + int(n in w) for n, u in enumerate(a)
                    )
                    data[Y, flavour] += copies * v
                    assert sum(flavour) * 2 == j and j // 2 - Y == 9 + 4 * m + i
        assert data.total() == sum(parts)
        if shift == 0:
            assert len(data) == comb(kappa + 4, 2) and max(data.values()) == copies
            assert (
                data[11 + 2 * m + kappa, (8 + 2 * m + kappa, 6 + 2 * m, 6 + 2 * m)]
                == copies
            )
        if shift < 6:
            print(
                "Coxeter number, m, level, by translation count, total, occupied source weights with length:",
                g,
                m,
                j,
                parts,
                data.total(),
                len(data),
            )


def run():
    independent()
    for g, kappa in ((3, 11), (4, 20), (6, 36)):
        size, det = polar(kappa)
        print(
            "Initial degree, size, ((block size, determinant), frequency):",
            kappa,
            size,
            det,
        )
        fixed(g, kappa, 1, 12)
    assert all(multinomial(w) > 0 for w in triples(13))
    print("Polarization and weight tests passed.")


if __name__ == "__main__":
    run()
