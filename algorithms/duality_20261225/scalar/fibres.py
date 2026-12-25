"""Exact fibre ranks of the scalar restriction, in all three small dimensions."""

from itertools import product
from math import comb, gcd
from collections import Counter
from flint import fmpz_mat, nmod_mat


def powers(n):
    for i in range(n + 1):
        for j in range(n + 1 - i):
            yield i, j, n - i - j


def multiply(p, a):
    q = Counter()
    for e, z in p.items():
        for k, x in enumerate(a):
            if x:
                t = list(e)
                t[k] += 1
                q[tuple(t)] += z * x
    return q


units = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def orthogonal():
    """Enumerate integer numerators of rational orthogonal frames."""
    for a, b, c, d in product(range(-2, 3), repeat=4):
        if a < 0 or gcd(a, b, c, d) != 1:
            continue
        n = a * a + b * b + c * c + d * d
        m = [
            (n - 2 * (c * c + d * d), 2 * (b * c - a * d), 2 * (b * d + a * c)),
            (2 * (b * c + a * d), n - 2 * (b * b + d * d), 2 * (c * d - a * b)),
            (2 * (b * d - a * c), 2 * (c * d + a * b), n - 2 * (b * b + c * c)),
        ]
        assert fmpz_mat(m).transpose() * fmpz_mat(m) == n * n * fmpz_mat(units)
        yield m


def test(planes):
    if planes == 3:
        frames = orthogonal()
    elif planes == 2:
        frames = [[(i, j, 0), (-j, i, 0)] for i, j in [(1, 0), (1, 1), (1, 2)]]
    else:
        frames = [[units[0]]]
    basis = list(powers(2 * planes + 1))
    target = (0, 3, 9, 36)[planes]
    rows = []
    for frame in frames:
        p = Counter({(0, 0, 0): 1})
        for u in frame:
            p = multiply(multiply(p, u), u)
        for v in units:
            q = multiply(p, v)
            y = [q[t] for t in basis]
            if nmod_mat(rows + [y], 251).rank() > len(rows):
                rows.append(y)
        if len(rows) == target:
            break
    assert len(rows) == target and fmpz_mat(rows).rank() == target
    print("spectators", planes, "rank", target, "columns", len(basis))
    if planes == 3:
        print("integer determinant", fmpz_mat(rows).det())


def hilbert(s, k):
    # Dynamic programming in the degree of one occupied plane.
    table = Counter({(0, 0): 1})
    for d in range(1, k + 1):
        dim = comb(2 * d + 2, 2)
        nxt = table.copy()
        for (m, y), c in table.items():
            for n in range(1, min(s - m, (k - y) // d) + 1):
                nxt[m + n, y + n * d] += c * comb(dim + n - 1, n)
        table = nxt
    return sum(table[m, k] for m in range(s + 1))


def coefficients(s, em):
    # Degree 2k on the spectators times the image of the power of degree 2s+1.
    labels = list(powers(2 * s + 1))

    def distribute(j, groups, slots):
        if j == s:
            e = slots
            yield (groups, e), 1
            return
        for t in powers(2):
            if all(a <= b for a, b in zip(t, slots)):
                for pair, n in distribute(
                    j + 1, groups + (t,), tuple(b - a for a, b in zip(t, slots))
                ):
                    yield pair, (1 if 2 in t else 2) * n

    return [
        {
            (i, tuple(tuple(x + y for x, y in zip(b, t)) for b, t in zip(em, g))): n
            for (g, i), n in distribute(0, (), e)
        }
        for e in labels
    ]


def graded_one():
    for k in range(6):
        m = Counter()
        rows = []
        for e in powers(2 * k):
            for q in coefficients(1, [e]):
                rows.append(q)
                for h in q:
                    if h not in m:
                        m[h] = len(m) + 1
        a = fmpz_mat([[r.get(h, 0) for h in m] for r in rows])
        z = a.rank()
        expected = 3 * comb(2 * k + 4, 2) if k else 10
        assert z == expected
        print("one spectator", k, a.nrows(), a.ncols(), z)


def polarized_two():
    # One row per orbit of monomials, one column per available output.
    from itertools import combinations_with_replacement

    def orbits(k):
        for d in range(0, k // 2 + 1):
            if d == k - d:
                yield from combinations_with_replacement(powers(2 * d), 2)
            else:
                yield from product(powers(2 * d), powers(2 * (k - d)))

    for k in range(4):
        entries = []
        cols = [(a, tuple(sorted(q))) for a in units for q in orbits(k + 2)]
        for m in orbits(k):
            for r in coefficients(2, m):
                result = Counter()
                for (a, mon), v in r.items():
                    result[a, tuple(sorted(mon))] += v
                entries.append([result[c] for c in cols])
        a = fmpz_mat(entries)
        assert a.ncols() == 3 * hilbert(2, k + 2) and a.nrows() == 21 * hilbert(2, k)
        print("two spectators", k, a.nrows(), a.ncols(), a.rank())


if __name__ == "__main__":
    for s in range(1, 4):
        test(s)
    graded_one()
    polarized_two()
    for s in range(1, 5):
        print("invariant dimensions", s, [hilbert(s, k) for k in range(7)])
