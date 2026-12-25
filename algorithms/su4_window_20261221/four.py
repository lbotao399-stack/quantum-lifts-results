"""Weyl denominator, fixed torus and opposite-sign bounds for SU(4)."""

from collections import Counter
from functools import cache
from unitary import dimension, stable_colour

roots = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (0, 1, 1), (1, 1, 1)]
folded = [(-1, 2), (1, 0), (2, -2), (0, 2)]


def denom(r):
    z = Counter({(0,) * len(r[0]): 1})
    for a in r:
        for k, m in list(z.items()):
            z[tuple(x + y for x, y in zip(k, a))] -= m
    return {k: m for k, m in z.items() if m}


D, E = map(denom, (roots, folded))
assert len(D) == 24 and len(E) == 8


@cache
def untwisted(c):
    if not c:
        return {(0, 0, 0): 1}
    v = Counter()
    k = c[-1]
    for (x, y, z), n in untwisted(c[:-1]).items():
        v[x, y, z] += 3 * n
        for a, b, d in roots:
            v[x + k * a, y + k * b, z + k * d] += n
            v[x - k * a, y - k * b, z - k * d] += n
    return v


@cache
def twisted(c):
    if not c:
        return {(0, 0): 1}
    k = c[-1]
    v = Counter()
    # Use the two outer pair differences in the four defining weights.
    for (x, y), n in twisted(c[:-1]).items():
        v[x, y] += n * (1 if k % 2 else 3)
        for sign in (-k, k):
            v[x + 2 * sign, y] += n
            v[x, y + 2 * sign] += n
            if not k % 2:
                v[x + sign, y + sign] += 2 * n
                v[x + sign, y - sign] += 2 * n
    return v


@cache
def colour(c, e):
    h = untwisted(c)
    a = sum(n * h.get(k, 0) for k, n in D.items())
    z = twisted(c)
    b = sum(n * z.get((2 * i + j, j), 0) for (i, j), n in E.items())
    assert not (a + e * b) % 2
    return (a + e * b) // 2


def finite(y, q, e):
    return dimension(y, q, e, colour)


def verify(rows, alt):
    assert rows.keys() == alt.keys() and len(rows) == 358
    assert sum(len(v["C"]) * 2 for v in rows.values()) == 8346
    from review import decompositions

    for d in range(15):
        for c in decompositions(d):
            for e in (1, -1):
                if d <= 4:
                    assert colour(c, e) == stable_colour(c, e)
    for t, row in rows.items():
        d = sum(t)
        assert row["opposite"] == [0] * (d + 1)
        for i in (0, 1):
            assert sum((-1) ** y * n[i] for y, n in enumerate(row["C"])) == (
                -1
            ) ** i * sum(row["H"][i::2])
        for y, h in enumerate(row["H"]):
            assert h - row["stable"][y] == int(t == (4, 2, 2, 2, 2) and y == 9)
            assert row["stable"][y] - row["products"][y] == int(
                not t or y in (2, 3, 4) and t == (y,) + (1,) * (d - y)
            )
    print("Signed Euler tests", 2 * len(rows))
