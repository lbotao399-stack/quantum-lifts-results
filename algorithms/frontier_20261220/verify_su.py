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
    import gzip
    import json
    from manifest import DATA

    assert len(rows) == 542
    maximal = [tuple(ord(x) - 64 for x in s) for s in controls()]
    assert alt.keys() == {
        s
        for s in rows
        if any(len(s) <= len(t) and all(x <= y for x, y in zip(s, t)) for t in maximal)
    }
    cart = {}
    with gzip.open(DATA / "su3-32-cartan.jsonl.gz", "rt") as f:
        for line in f:
            row = json.loads(line)
            t = tuple(row["t"])
            y = row["Y"]
            count = row["cartan"]
            assert (t, y) not in cart and 0 <= count <= min(
                row["C"], rows[t]["stable"][y]
            )
            if "basic" in row:
                assert t == (y,) and y in (2, 3) and row["basic"] == count == 1
            else:
                assert count == len(row["parents"])
                for a, b, m, n, k, cols in row["parents"]:
                    a = tuple(a)
                    assert b == k == 0 and n in (1, 2, 3) and sum(a) + n == sum(t)
                    assert (
                        m == y - (n if n > 1 else 0)
                        and len(cols) == 1
                        and 0 <= cols[0] < cart[a, m]
                    )
                    assert len(a) <= len(t) and all(u <= v for u, v in zip(a, t))
                    assert all(u >= v for u, v in zip(a + (0,) * len(t), t[1:]))
            cart[t, y] = count

    # All allowed vertical strips on the length-seven rectangle.
    seven = {
        t
        for t in rows
        if len(t) >= 5
        and all(x - v in (0, 1) for x, v in zip(t, (2,) * 5 + (0,) * len(t)))
    }
    assert len(seven) == 9
    opposite = {
        (7, 4, 4): {10},
        (8, 4, 4): {10, 11},
        (7, 5, 4): {10},
        (5, 4, 4, 2): {10},
    }
    assert seven | (opposite.keys() - {(5, 4, 4, 2)}) <= alt.keys()
    product = (4, 3, 3, 2, 2)
    for t, r in rows.items():
        for y, h in enumerate(r["H"]):
            stable = r["stable"][y]
            extra = int(y in opposite.get(t, ()))
            assert r["opposite"][y] == extra
            mixed = int(y == 9 and t == product)
            assert h - stable == extra + int(y == 7 and t in seven) + mixed, (
                t,
                y,
                h,
                stable,
            )
            hook = int(not t or y in (2, 3) and t == (y,) + (1,) * (sum(t) - y))
            assert r["products"][y] == stable - hook + mixed
            assert r["proper_by_sign"][y][1 - y % 2] == 0
            if t and len(t) <= 5 and all(x <= w for x, w in zip(t, product)):
                assert cart.get((t, y), 0) == stable
            if t in opposite or y == 7 and t in seven:
                assert cart.get((t, y), 0) == stable
        for bit in (0, 1):
            euler = sum((-1) ** y * c[bit] for y, c in enumerate(r["C"]))
            reached = sum(
                (-1) ** y * v for y, v in enumerate(r["stable"]) if y % 2 == bit
            )
            missing = euler - reached
            if t in opposite:
                assert missing == sum((-1) ** y for y in opposite[t] if y % 2 != bit)
            else:
                assert missing == -int((t in seven or t == product) and bit == 1)
    # Check the second-prime signed targets in incidence.cpp against
    # the actual signed primary matrices, and the Cartan minor.
    for t, y, bit, n, i, j in [
        ((2,) * 6, 7, 1, 391, 206, 185),
        (product, 9, 1, 24356, 12847, 11459),
        (product, 10, 1, 17093, 11459, 5634),
        ((5, 4, 4, 2), 10, 1, 28106, 14226, 13879),
        ((3, 2, 2, 2, 2, 2), 9, 1, 1969, 1371, 598),
        ((7, 3, 3, 2), 11, 0, 18911, 11012, 7899),
        ((6, 2, 2, 2, 2), 10, 0, 6828, 4185, 2615),
    ]:
        r = rows[t]
        assert (
            r["C"][y][bit],
            r["rank_by_sign"][y - 1][bit],
            r["rank_by_sign"][y][bit],
        ) == (n, i, j)
    assert cart[(6, 2, 2, 2, 2), 10] == 28
    assert cart[product, 9] == 49 and rows[product]["products"][9] == 50
    assert rows[product]["routes"]["-1,9"]["parents"][-1] == [
        [3, 3, 2, 2, 2],
        1,
        7,
        2,
        0,
        [8],
    ]
    print("Stable translations and extra product on (4,3,3,2,2) passed")
    print("Coverage of independent ungraded checks", len(alt))
    print("Cartan product ranks", len(cart), "positions, 28/28 on the order-two target")
    print(
        "Excesses at length seven",
        len(seven),
        "opposite conjugation",
        sum(map(len, opposite.values())),
    )
