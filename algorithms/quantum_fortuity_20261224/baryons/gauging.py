"""Finite baryon gauging. Invariant jets, translations and three-cluster couplings."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb
from flint import fmpz_mat

from poles import colours, value


@cache
def arrangements(d, k):
    if d == 0:
        return ((),) if not k else ()
    return tuple(
        (i,) + p
        for i in range(k + 1)
        for p in arrangements(d - 1, k - i)
        if not p or i >= p[0]
    )


def words(a, b, k):
    return [
        (u, v)
        for i in range(k + 1)
        for u in arrangements(a, i)
        for v in arrangements(b, k - i)
    ]


def in_product(a, b, d):
    return any(
        (i - j) % d == 0
        for i in range(a + 1)
        for j in range(b + 1)
        if 0 < i + j < a + b
    )


def independent(a, b, k):
    columns = words(a, b, k)
    relations = []
    if a == b == 1:
        # The k-th divided derivative of b tilde b is a determinant of meson jets.
        relations.append([1] * len(columns))
    for x, y in words(a, b, k - 1):
        row = Counter()
        for side, w in enumerate((x, y)):
            for i, r in enumerate(w):
                w1 = list(w)
                w1[i] += 1
                u = tuple(sorted(w1, reverse=True))
                row[(x, u) if side else (u, y)] += r + 1
        relations.append([row[x] for x in columns])
    return len(columns) - (fmpz_mat(relations).rank() if relations else 0)


def invariant_test():
    count = 0
    for d in range(2, 8):
        expected = [1] + [0] * 12
        for i in range(2, d + 1):
            for j in range(i, 13):
                expected[j] += expected[j - i]
        for a in range(2 * d + 2):
            for b in range(2 * d + 2):
                if a + b == 0 or (a - b) % d:
                    continue
                outside = not in_product(a, b, d)
                assert outside == ((a, b) in ((d, 0), (0, d), (1, 1)))
                if not outside:
                    continue
                sizes = [independent(a, b, k) for k in range(13)]
                assert sizes == ([0] + [1] * 12 if a == b else expected)
                count += len(sizes)
        print("Order", d, "positive charge, generators by derivative", expected)
    print("Invariant jets after products and translations passed in", count, "cases.")


def cross_sign(i, j):
    # Oriented product: minus in the earlier cluster and plus in the later.
    return (-1) ** (i[1] * j[0])


def top_ratio(i, j):
    a, b = i
    c, d = j
    return Fraction(
        (-1) ** (b * c) * comb(a + b, b) * comb(c + d, d), comb(a + b + c + d, b + d)
    )


def clusters(n, p):
    """Keep three separated groups in the bare colour contractions."""
    first = tuple(range(n))
    second = tuple(range(n, 2 * n))
    w = [first] * p + [second] * p
    positions = [(i + 2) ** 3 - i for i in range(2 * p)]
    z = {g: value(n, p, w, positions, g) for g in combinations(range(2 * p), p)}
    extreme = z[tuple(range(p))]
    assert extreme
    tests = 0
    for s in range(1, p):
        # Group the high insertions into s and p-s. Sum over signs independently.
        table = Counter()
        for g, v in z.items():
            table[sum(i < s for i in g), sum(s <= i < p for i in g)] += v
        for a in range(s + 1):
            for c in range(p - s + 1):
                left = (a, s - a)
                right = (c, p - s - c)
                low = (p - a - c, a + c)
                total = (low[1], low[0])
                norm = sum(v for g, v in z.items() if sum(i < p for i in g) == a + c)
                norm *= cross_sign(total, low)
                assert norm == comb(p, a + c) * extreme
                triple = (
                    table[a, c]
                    * cross_sign(left, right)
                    * cross_sign(left, low)
                    * cross_sign(right, low)
                )
                assert triple / norm == top_ratio(left, right)
                tests += 1
    colours.cache_clear()
    return tests


def closure():
    tests = 0
    for d in range(2, 9):
        for p in range(1, 37):
            for b in range(p + 1):
                a = p - b
                if (a - b) % d:
                    continue
                if min(a, b):
                    i, j = (1, 1), (a - 1, b - 1)
                elif a:
                    i, j = (d, 0), (a - d, 0)
                else:
                    i, j = (0, d), (0, b - d)
                assert top_ratio(i, j) != 0 and (j[0] - j[1]) % d == 0

                # Twice the conformal weights, with a fixed rank >=3.
                def twice(pair):
                    u, v = pair
                    return 3 * (u + v) + 2 * u * v

                lag = i[0] * j[1] + i[1] * j[0]
                assert twice(i) + twice(j) + 2 * lag == twice((a, b))
                assert top_ratio(i, j) == (-1) ** lag * top_ratio(j, i)
                tests += 1
    print("Finite-group module steps and exchange signs passed in", tests, "cases.")


def run():
    invariant_test()
    checks = sum(
        clusters(n, p)
        for n, p in ((3, 2), (4, 2), (5, 2), (3, 3), (4, 3), (5, 3), (3, 4))
    )
    print("Independent grouped colour couplings passed in", checks, "cases.")
    closure()


if __name__ == "__main__":
    run()
