"""Direct type A2 Weyl denominator and twisted traces for the native audit."""

from collections import Counter
from functools import cache
from unitary import dimension

ROOTS = ((1, 0), (0, 1), (1, 1))


@cache
def ordinary(c):
    if not c:
        return {(0, 0): 1}
    k = c[-1]
    a = Counter()
    for (x, y), m in ordinary(c[:-1]).items():
        a[x, y] += 2 * m
        for r, s in ROOTS:
            a[x + k * r, y + k * s] += m
            a[x - k * r, y - k * s] += m
    return a


@cache
def folded(c):
    if not c:
        return {0: 1}
    k = c[-1]
    a = Counter()
    for x, m in folded(c[:-1]).items():
        if k % 2:
            a[x - 2 * k] -= m
            a[x + 2 * k] -= m
        else:
            a[x] += 2 * m
            a[x + k] += 2 * m
            a[x - k] += 2 * m
            a[x + 2 * k] += m
            a[x - 2 * k] += m
    return a


@cache
def colour(c, e):
    a = ordinary(c)
    # (1-u)(1-v)(1-uv) = 1-u-v+u^2 v+u v^2-u^2 v^2.
    n = sum(
        m * a.get((i, j), 0)
        for i, j, m in [
            (0, 0, 1),
            (1, 0, -1),
            (0, 1, -1),
            (2, 1, 1),
            (1, 2, 1),
            (2, 2, -1),
        ]
    )
    b = folded(c)
    k = b.get(0, 0) - b.get(4, 0)
    assert not (n + e * k) % 2
    return (n + e * k) // 2


def finite(y, q, e):
    return dimension(y, q, e, colour)


def controls():
    # ASCII codes for the maximal transposed shapes, A = 1.
    return ("CCCBB", "CCBBBA", "CBBBBAA", "HDD", "GED", "FEE")


def verify(rows, alt):
    assert len(rows) == 542
    maximal = [tuple(ord(x) - 64 for x in s) for s in controls()]
    assert alt.keys() == {
        s
        for s in rows
        if any(len(s) <= len(t) and all(x <= y for x, y in zip(s, t)) for t in maximal)
    }
    assert rows[7, 4, 4]["opposite"][10] == 1
    for t, r in rows.items():
        for y, h in enumerate(r["H"]):
            diff = h - r["stable"][y]
            if diff:
                assert t in alt, (t, y, diff)
            assert r["products"][y] >= r["stable"][y] - int(
                not t or y in (2, 3) and t == (y,) + (1,) * (sum(t) - y)
            )
    print("Coverage of independent ungraded checks", len(alt))
