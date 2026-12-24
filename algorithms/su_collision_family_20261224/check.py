"""Finite identities used in the two-block transfer, with no scan of lower-rank cochains."""

from collections import Counter
from itertools import combinations, product
from math import prod
from flint import fmpz_mat, fmpq_mat, fmpz_poly


def jordan(values):
    return fmpz_mat(
        [
            [x if i == j else int(j == i + 1 and x == y) for j, y in enumerate(values)]
            for i, x in enumerate(values)
        ]
    )


def sylvester(a, b):
    # X -> aX - Xb in the rectangular matrix units.
    entries = list(product(range(a.nrows()), range(b.nrows())))
    return fmpz_mat(
        [
            [a[i, k] * int(j == h) - b[h, j] * int(i == k) for k, h in entries]
            for i, j in entries
        ]
    )


def check_pair(n):
    # Both blocks have a repeated root and a nontrivial Jordan part.
    u, v = [-2, -2], [1, 1] + list(range(2, n - 2))
    assert len(v) == n - 2
    mean = sum(u + v)
    u, v = ([n * x - mean for x in seq] for seq in (u, v))
    a, b = jordan(u), jordan(v)
    result = prod(x - y for x in u for y in v)
    assert sum(u + v) == 0 and result == a.charpoly().resultant(b.charpoly())
    for x, y in ((a, b), (b, a)):
        ad = sylvester(x, y)
        assert ad.det() == result
        left = fmpq_mat(ad).inv() * result
        assert all(q.denominator == 1 for q in left.entries())
        for mat in (left * ad, ad * left):
            assert all(
                mat[i, j] == int(i == j) * result
                for i in range(mat.nrows())
                for j in range(mat.ncols())
            )

    # At a simple cross collision test the eigenframe and regular Jordan model.
    roots = [0, 0] + list(range(2, n))
    center = sum(roots)
    roots = [x * n - center for x in roots]
    s = jordan(roots)
    assert sum(roots) == 0
    for h in (-3, 1, 4):
        a0 = roots.copy()
        a0[0] -= h
        a0[1] += h
        x = fmpz_mat([[int(i == j) * r for j in range(n)] for i, r in enumerate(a0)])
        p = fmpq_mat([[int(i == j) for j in range(n)] for i in range(n)])
        p[0, 1] = p[0, 0] / (2 * h)
        x[0, 1] = 1
        assert p.inv() * x * p == jordan(a0)
    # A regular matrix is cyclic: the lowest vector of every Jordan block generates.
    vector = fmpz_mat([[int(j > 0)] for j in range(n)])
    orbit = []
    for _ in range(n):
        orbit.append(vector.entries())
        vector = s * vector
    assert fmpz_mat(orbit).rank() == n
    assert s.charpoly().discriminant() == 0
    assert s.charpoly().gcd(s.charpoly().derivative()) == fmpz_poly([-roots[0], 1])


def occupations(n, u, h):
    # Extremize pole order, minimum filtration, maximum filtration separately.
    weights = (
        [2] + [1] * (2 * n - 4) + [0] * ((n - 2) ** 2 + 1) + [-1] * (2 * n - 4) + [-2]
    )
    assert len(weights) == n * n - 1
    target = (8 - u, 8 - u, u, u, h)
    filt = {(0, 0, 0, 0, 0): (0, 0, 0)}
    for a, b, c, p, q in product(
        range(2), range(2), range(2), range(u + 1), range(u + 1)
    ):
        if b + c + p + q == 0:
            continue
        step = (b, c, p, q, 1 - a)
        odd = (a + b + c) % 2 == 0
        new = {}
        for counts, (w, low, high) in filt.items():
            cap = min((t - i) // j for t, i, j in zip(target, counts, step) if j)
            if odd:
                cap = min(cap, len(weights))
            for r in range(cap + 1):
                dest = tuple(i + j * r for i, j in zip(counts, step))
                before, lo, hi = new.get(dest, (-1, 99, -1))
                total = w + (sum(weights[:r]) if odd else 2 * r)
                new[dest] = (max(before, total), min(lo, low + r), max(hi, high + r))
        filt = new
    return filt[target]


def partitions(m, d):
    q = [1] + [0] * d
    for h in range(1, m + 1):
        for k in range(h, d + 1):
            q[k] += q[k - h]
    return q


def binomial_rows(n, d):
    # Explicit monomial comparison of partitions in at most n rows, through degree d.
    count = Counter()

    def descend(last, remaining, degree):
        count[degree] += 1
        if remaining:
            for v in range(1, min(last, d - degree) + 1):
                descend(v, remaining - 1, degree + v)

    descend(d, n, 0)
    return [count[k] for k in range(d + 1)]


def scalar_trace(n):
    # Cross pairs vanish by the resultant. For disjoint pairs the coefficient of the
    # distinguished image vanishes already on the block, even before any trace factor.
    vals = [i + 1 for i in range(n - 2)]
    z = [-sum(vals)] * 2 + [2 * x for x in vals]
    assert sum(z) == 0 and len(set(z)) == n - 1
    target = prod((z[0] - x) ** 80 for x in z[2:])
    cases = Counter()
    value = 0
    for pair in combinations(range(n), 2):
        rest = [x for i, x in enumerate(z) if i not in pair]
        cross = prod(z[i] - y for i in pair for y in rest)
        hits = len(set(pair) & {0, 1})
        cases[hits] += 1
        if hits == 1:
            assert cross == 0
        else:
            assert cross != 0
        contribution = int(hits == 2) * cross**39
        value += cross * sum(x**2 for x in rest) * contribution
    assert (
        cases[2] == 1 and cases[1] == 2 * (n - 2) and cases[0] == (n - 2) * (n - 3) // 2
    )
    assert value == target * sum(x**2 for x in z[2:])

    # Independent conductor test. The complementary discriminant kills disjoint pairs.
    def ordinary(v):
        total = 0
        for pair in combinations(range(n), 2):
            leftover = [j for j in range(n) if j not in pair]
            total += (
                prod(v[i] - v[j] for i in pair for j in leftover)
                * prod((v[i] - v[j]) ** 2 for i, j in combinations(leftover, 2))
                * sum(v[i] ** 2 for i in leftover)
            )
        return total

    conduct = prod((z[0] - x) ** 2 for x in z[2:]) * prod(
        (x - y) ** 2 for x, y in combinations(z[2:], 2)
    )
    assert ordinary(z) == ordinary(z[::-1]) == conduct * sum(x * x for x in z[2:])
    return cases[0], cases[1]


def run():
    if not __debug__:
        raise RuntimeError("enable assertions")
    for n in range(4, 13):
        check_pair(n)
        s = occupations(n, 0, 3)
        r = occupations(n, 1, 4)
        p = occupations(n, 1, 3)
        assert s[0] // 2 <= 10 and p[0] // 2 <= 11 and s[1] >= 8 and r[1] >= 7
        assert max(s[2], r[2], p[2]) <= 16
        assert (16 - s[1]) + s[0] // 2 + (17 - r[1]) + p[0] // 2 + 1 <= 40
        dims = partitions(n - 2, 24)
        assert dims == binomial_rows(n - 2, 24)
        if n <= 6:
            assert dims[10] == (6, 14, 23)[n - 4]
        print(
            "N, (weight,min,max) source/image/primitive, disjoint/overlap, level, bound ten steps later:",
            n,
            s,
            r,
            p,
            scalar_trace(n),
            52 + 160 * (n - 2),
            dims[10],
        )
    print("Jordan, resultant, pole, trace and partition checks passed")


if __name__ == "__main__":
    run()
