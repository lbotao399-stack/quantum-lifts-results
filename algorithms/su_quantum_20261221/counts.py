"""Full sectors and the independent characteristic-zero character calculation."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import prod, factorial
import csv
import gzip
import json
import sys
from algebra import SU

sys.path.insert(0, str(SU))
from review import evaluate, decompositions, decompose


@cache
def powers(n, y, k):
    """Power sums of the free graded symmetric algebra at length y and excess k."""
    if not y:
        return {(): Fraction(1)} if not k else {}
    z = Counter()
    for m in range(2, min(n, y) + 1):
        for h in range(k + 1):
            for cycle in range(1, y // m + 1):
                if cycle * h > k:
                    break
                small = powers(n, y - m * cycle, k - h * cycle)
                if not small:
                    continue
                for c in decompositions(m + h):
                    r = evaluate((m,) + (1,) * h, c)
                    if not r:
                        continue
                    zc = prod(i**j * factorial(j) for i, j in Counter(c).items())
                    factor = Fraction(m * r * (-1) ** (h * (cycle - 1)), y * zc)
                    for q, v in small.items():
                        z[
                            tuple(sorted(q + tuple(cycle * i for i in c), reverse=True))
                        ] += factor * v
    return {c: u for c, u in z.items() if u}


def vertical(u, t):
    return all(0 <= b - a <= 1 for a, b in zip(u, t))


def character(rows, n):
    y = 2 * n + 3
    top = (2 * n - 2, 4, 4)
    free, finite = {}, {}
    for t in sorted(
        product(range(top[0] + 1), range(5), range(5)), key=lambda x: (sum(x), x)
    ):
        if sum(t) < y or not t[0] >= t[1] >= t[2]:
            continue
        r = rows[t]
        d = sum(v * evaluate(t, c) for c, v in powers(n, y, sum(t) - y).items())
        assert d >= 0 and d.denominator == 1
        h = r["H"][y]
        assert h == r["stable"][y]
        a = sum(q for u, q in free.items() if vertical(u, t))
        b = sum(q for u, q in finite.items() if vertical(u, t))
        free[t] = int(d) - a
        finite[t] = h - b
        assert 0 <= finite[t] <= free[t]
        print(
            t,
            "free, finite",
            d,
            h,
            "translated",
            a,
            b,
            "new relation count",
            free[t] - finite[t],
        )
    assert (d, h, a, b, free[top] - finite[top]) == {
        3: (9, 1, 6, 0, 2),
        4: (139, 30, 108, 18, 19),
    }[n]


def weyl(w):
    a = Counter({w: 1})
    for i, j in ((0, 1), (2, 3), (2, 4), (3, 4)):
        for t, b in list(a.items()):
            if t[j]:
                z = list(t)
                z[i] += 1
                z[j] -= 1
                a[tuple(z)] -= b
    return {w: q for w, q in a.items() if q}


def verify(n):
    d = SU / "data"
    stem = f"su{n}"
    cap = {3: 30, 4: 28}[n]
    diagrams = {tuple(q["t"]): q for q in json.load(gzip.open(d / (stem + ".json.gz")))}
    print("SU", n)
    character(diagrams, n)
    nonstable = Counter()
    for t, r in diagrams.items():
        for y, (h, f) in enumerate(zip(r["H"], r["stable"])):
            if h == f:
                continue
            assert h - f == 1
            if n == 4:
                assert (t, y) == ((4, 2, 2, 2, 2), 9)
            elif y == 7:
                assert len(t) >= 5 and vertical(
                    (2, 2, 2, 2, 2) + (0,) * (len(t) - 5), t
                )
            else:
                assert (t, y) == ((7, 4, 4), 10)
            z = decompose(t, cap)
            print("excess", t, "length", y, "states", sum(z.values()))
            for w, m in z.items():
                nonstable[w, y, -1] += m
    R = {}
    cols = [
        "finite_cochains",
        "Q0_in",
        "Q0_out",
        "classical",
        "stable_image",
        "proper_products",
    ]
    total = Counter()
    levels = Counter()
    with gzip.open(d / (stem + ".csv.gz"), "rt") as f:
        for r in csv.DictReader(f):
            w = tuple(
                int(r[k])
                for k in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3")
            )
            y, c = int(r["Y"]), int(r["C"])
            v = [int(r[k]) for k in cols]
            assert v[0] - v[1] - v[2] == v[3]
            assert v[3] - v[4] == nonstable.pop((w, y, c), 0)
            levels[int(r["j"])] += v[3] - v[4]
            total.update(dict(zip(cols, v)))
            if c == -1:
                R[w, y] = v
    assert not nonstable
    print("quantum quotient by level", sorted((j, x) for j, x in levels.items() if x))
    print(
        "full / stable / difference",
        total["classical"],
        total["stable_image"],
        total["classical"] - total["stable_image"],
    )
    assert (total["classical"], total["stable_image"]) == {
        3: (15945940, 15945499),
        4: (18092279, 18092273),
    }[n]
    for spin in range(4, 1, -1):
        for s in range(5):
            w = (s, s, 2 * n - 2 - s, 4 - s, 4 - s)
            y = sum(w) - spin
            a = [
                sum(c * R[v, y][i] for v, c in weyl(w).items())
                for i in range(len(cols))
            ]
            assert a[3:5] == list(COMPACT[n][4 - spin][s])
            print("spin twice, dots each, length", spin, s, y, *a)


COMPACT = {
    3: [
        [(0, 0), (15, 15), (0, 0), (5, 5), (0, 0)],
        [(1, 1), (0, 0), (26, 25), (0, 0), (0, 0)],
        [(0, 0), (0, 0), (0, 0), (2, 2), (0, 0)],
    ],
    4: [
        [(0, 0), (453, 453), (0, 0), (257, 257), (0, 0)],
        [(30, 30), (0, 0), (771, 770), (0, 0), (12, 12)],
        [(0, 0), (136, 136), (0, 0), (111, 111), (0, 0)],
    ],
}
if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for n in (3, 4):
        verify(n)
