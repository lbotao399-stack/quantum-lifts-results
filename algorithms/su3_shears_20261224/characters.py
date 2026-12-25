"""Exact characters of the rank-two families after removing both total derivatives."""

from collections import Counter
from functools import cache
from itertools import product
from math import comb

TRIPLES = list(product((0, 1), repeat=3))


def triples(n):
    return [(i, j, n - i - j) for i in range(n + 1) for j in range(n + 1 - i)]


def choices(b, k, separate):
    # The three flavour positions are printed before the two derivative orders.
    base = Counter()
    splits = (
        ((p, q) for p in triples(2) for q in triples(k))
        if separate
        else ((p, (0, 0, 0)) for p in triples(k + 2))
    )
    for p, q in splits:
        base[tuple(b + x + y for x, y in zip(p, q))] += 1
    result = [Counter() for r in range(4)]
    for x, y, z in product(TRIPLES, repeat=3):
        shift = tuple(i - j - m for i, j, m in zip(x, y, z))
        dots = sum(y), sum(z)
        out = result[sum(x)]
        for t, count in base.items():
            w = tuple(i + j for i, j in zip(t, shift)) + dots
            out[w] += count
    return result


@cache
def row_removals(shape):
    # The interlacing inequalities for the last commuting label.
    ranges = [range(lo, hi + 1) for hi, lo in zip(shape, shape[1:] + (0,))]
    return [tuple(j for j in row if j) for row in product(*ranges)]


@cache
def dot_removals(shape):
    out = []
    for v in product((0, 1), repeat=len(shape)):
        row = [i - j for i, j in zip(shape, v)]
        if all(j >= k for j, k in zip(row, row[1:])):
            out.append(tuple(j for j in row if j))
    return out


@cache
def strips(shape, dots=2, flavours=3):
    if len(shape) > flavours and shape[flavours] > dots:
        return Counter()
    if dots == flavours == 0:
        return Counter({(): 1}) if not shape else Counter()
    out = Counter()
    for sub in dot_removals(shape) if dots else row_removals(shape):
        count = sum(shape) - sum(sub)
        for word, mult in strips(
            sub, max(0, dots - 1), flavours - int(dots == 0)
        ).items():
            out[word + (count,)] += mult
    return out


def pieri(shape, r):
    for row in product((0, 1), repeat=len(shape) + r):
        if sum(row) != r:
            continue
        p = tuple(i + j for i, j in zip(shape + (0,) * r, row))
        if all(x >= y for x, y in zip(p, p[1:])) and (len(p) <= 3 or p[3] <= 2):
            yield tuple(i for i in p if i)


def horizontal_check(b, k, separate, target):
    # Translate by every direction, then divide the character by the two
    # free derivative series. At order four the quotient has to vanish.
    shapes = [(b + k + 2 - i, b + i, b) for i in range(3 if separate else 1)]
    if target:
        shapes = [(a - 2, h - 2, c - 2, 2, 2) for a, h, c in shapes]
    all_terms = []
    for r in range(5):
        data = Counter()
        for t in shapes:
            for u in pieri(t, r):
                data.update(strips(u))
        all_terms.append(data)
    ans = []
    for r in range(5):
        coeff = Counter(all_terms[r])
        for i, j in ((0, 1), (1, 0), (1, 1)):
            if r < i + j:
                continue
            for (a, h, c, p, q), m in all_terms[r - i - j].items():
                coeff[a, h, c, p + i, q + j] += (-1) ** (i + j) * m
        assert all(m >= 0 for m in coeff.values())
        if target:
            coeff = Counter(
                {
                    (a + 2, h + 2, c + 2, p - 2, q - 2): m
                    for (a, h, c, p, q), m in coeff.items()
                    if m
                }
            )
        ans.append(+coeff)
    assert not ans[4]
    return ans[:4]


def character_test(b, k, separate):
    expected = choices(b, k, separate)
    for target in (False, True):
        assert horizontal_check(b, k, separate, target) == expected
        strips.cache_clear()
    base = 6 * comb(k + 2, 2) if separate else comb(k + 4, 2)
    assert [sum(c.values()) for c in expected] == [
        base * 64 * comb(3, r) for r in range(4)
    ]
    ranks = Counter()
    for r, table in enumerate(expected):
        for (a, h, c, p, q), n in table.items():
            assert a + h + c + p + q == 3 * b + k + 2 + r
            ranks[2 * (a + h + c) + 3 * (p + q)] += n
    assert sum(ranks.values()) == 512 * base
    print(
        "Residual counts, shift, separated, base, ranks by level:",
        b,
        k,
        separate,
        base,
        [ranks[j] for j in sorted(ranks)],
    )
    if (b, k, separate) == (8, 10, False):
        t = expected[0]
        assert t[19, 8, 8, 1, 0] == 3
        assert t[18, 8, 8, 1, 1] == 9 and t[18, 8, 8, 2, 0] == 3
        assert t[12, 11, 11, 1, 1] == 9 and t[12, 11, 11, 2, 0] == 3
        assert t[12, 11, 11, 1, 1] - t[12, 11, 11, 2, 0] == 6
        assert sum(ranks.values()) == 46592
        print(
            "Balanced (12,11,11), dots (1,1):",
            t[12, 11, 11, 1, 1],
            "including singlets",
            t[12, 11, 11, 1, 1] - t[12, 11, 11, 2, 0],
        )
    return ranks


def examples():
    # k, odd translations, final flavour weight, orbits, total, singlets
    for k, r, w, orbits, dim, singlet in [
        (10, 0, (12, 11, 11), 1, 9, 6),
        (12, 0, (12, 12, 12), 1, 54, 36),
        (12, 1, (13, 12, 12), 1, 162, 108),
        (13, 2, (13, 13, 13), 1, 162, 108),
        (20, 0, (15, 15, 14), 2, 18, 12),
        (36, 0, (20, 20, 20), 2, 18, 12),
    ]:
        t = choices(8, k, k in (12, 13))[r]
        assert sum(w) == 26 + k + r - 2
        assert orbits * t[w + (1, 1)] == dim
        assert orbits * (t[w + (1, 1)] - t[w + (2, 0)]) == singlet
        print(
            "Level, weight, length, dots (1,1) rank, singlets:",
            2 * sum(w) + 6,
            w,
            k + 13,
            dim,
            singlet,
        )
        if not r and k in (10, 20, 36):
            # Both mixed derivatives have the requisite scalar degrees.
            for i, j in product(range(3), repeat=2):
                x = tuple(v + (i == q) + (j == q) for q, v in enumerate(w))
                assert sum(x) == 26 + k and min(x) >= 8
                powers = [k + 13 - 3 - (sum(x) - v - 6) for v in x]
                assert powers[i] >= 2 and powers[j] >= 2


def minimum(g, m):
    return {3: 10, 4: 20, 6: 36}[g] + (2 * g - 2) * (m - 1)


def family(g, start, stop):
    # First group by excitation, then by preserved output length and dots.
    orbits = 1 if g == 3 else 2
    tally = Counter()
    for m in range(1, (stop - 40) // 12 + 1):
        begin = minimum(g, m)
        for k in range(begin, (stop - 40 - 12 * m) // 2 + 1, 1 if g == 3 else 2):
            dim = comb(k + 4, 2) if k < begin + 2 else 6 * comb(k + 2, 2)
            for r, s in product(range(4), range(7)):
                j = 40 + 12 * m + 2 * k + 2 * r + s
                if j <= stop:
                    tally[j] += orbits * dim * comb(3, r) * comb(6, s)
    assert min(tally) == start
    for j in range(start, stop + 1):
        total = 0
        for dots in range(j % 2, 7, 2):
            d = (j - dots) // 2
            for length in range(1, d + 1):
                m, r = divmod(d - length - 9, 4)
                if m <= 0:
                    continue
                k = length - 11 - 2 * m
                if g != 3 and k % 2:
                    continue
                if k < minimum(g, m):
                    continue
                dim = (
                    (k + 3) * (k + 4) // 2
                    if k < minimum(g, m) + 2
                    else 3 * (k + 1) * (k + 2)
                )
                ways = sum(
                    comb(3, p) * comb(3, dots - p) for p in range(4) if dots >= p
                )
                total += ways * (1, 3, 3, 1)[r] * orbits * dim
        assert total == tally[j]
    print(
        "Coxeter number, levels",
        g,
        start,
        "to",
        start + 12,
        [tally[j] for j in range(start, start + 13)],
    )
    return tally


def run():
    row = character_test(8, 10, False)
    character_test(8, 12, True)
    character_test(10, 14, False)
    examples()
    for g, j in [(3, 72), (4, 92), (6, 124)]:
        result = family(g, j, j + 80)
        if g == 3:
            assert result[72] == 91 and result[73] == 546 and result[74] == 1743
            assert result[74] == row[74] + 105
        if g == 4:
            assert result[92] == 552 and result[93] == 3312 and result[94] == 9936


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    run()
