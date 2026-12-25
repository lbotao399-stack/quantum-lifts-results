"""Exact F4 multiplicities through 27, both quotients, and all possible state maps."""

from pathlib import Path
from fractions import Fraction
from functools import cache
import sys
from weyl import mult

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "adjoint_paths_20261222"))
from hooks import bound, code, vert, c as ch
from ledger import load, expand
from engine import digest


def shape(s):
    return tuple(ord(i) - 64 for i in s)


@cache
def lr(u, v, t):
    if sum(u) + sum(v) != sum(t):
        return 0
    n = sum(
        Fraction(
            ch.character(u, a)
            * ch.character(v, b)
            * ch.character(t, tuple(sorted(a + b, reverse=True))),
            ch.cen(a) * ch.cen(b),
        )
        for a in ch.partitions(sum(u))
        for b in ch.partitions(sum(v))
    )
    assert n >= 0 and int(n) == n
    return int(n)


def excess(t):
    # One DD scalar and two quadratic factors. Translate either the first
    # factor, one of the two quadratics, or none.
    a = sum(lr(u, v, t) for u in ((4, 4),) if sum(t) == 12 for v in ((4,), (2, 2)))
    if sum(t) == 12:
        return a, 0
    assert sum(t) == 13
    a = sum(lr(u, v, t) for u in ((5, 4), (4, 4, 1)) for v in ((4,), (2, 2)))
    b = sum(lr((4, 4), v, t) * lr((2,), (2, 1), v) for v in ch.partitions(5))
    return a, b


def relations(rows):
    lost = {}
    for name in ("HD", "GDA", "HCA", "EDC", "FDB", "FCC"):
        t = shape(name)
        _, h, _, s, g = rows[t, 1, 12]
        assert h == g and s == bound(t, 12, "F4")
        lost[t] = excess(t)[0] - (h - s)
        assert lost[t] == int(name in ("HD", "EDC", "FDB"))
    assert lr((4, 4), (2,), shape("DDB")) == 1
    assert rows[shape("DDB"), 1, 10][1] == rows[shape("DDB"), 1, 10][3] == 1
    for name, raw, r in [("FDC", 5, 3), ("HDA", 3, 1), ("GCC", 0, 0)]:
        t = shape(name)
        u, w = excess(t)
        d = sum(m * lr(s, (1,), t) for s, m in lost.items())
        a = lr(shape("DDB"), (2, 1), t)
        assert (u + w, d + a) == (raw, r)
        n, h, _, s, g = rows[t, 1, 12]
        assert g == s + raw - r == h - 1
        print(
            name,
            "cochains",
            n,
            "H",
            h,
            "marked",
            s,
            "translated DD",
            u,
            "translated quadratic",
            w,
            "relations",
            d,
            a,
            "products",
            g,
        )


def verify(write):
    digest(Path(__file__))
    rows = load(here / "data", 27, (1,))
    assert len(rows) == 2994
    relations(rows)
    initial = {
        (shape(s), y)
        for s, y in [
            ("DD", 8),
            ("CCC", 9),
            ("IC", 12),
            ("GCC", 12),
            ("FDC", 12),
            ("HDA", 12),
        ]
    }
    fixed = set()
    for (t, b, y), (_, h, r, s, g) in rows.items():
        if y == sum(t):
            fixed.add((t, y))
        if not h:
            fixed.update(((t, y - 1), (t, y)))
    table = {}
    for (t, b, y), (n, h, r, s, g) in rows.items():
        name = code(t)
        if not t:
            table[t, b, y] = n, r, h, s, s, 0, 0, 0, 0
            continue
        assert s <= bound(t, y, "F4")
        if s < h:
            assert s == bound(t, y, "F4"), (name, y, s, h)
        missing = sum(vert(z, t) for z, k in initial if k == y)
        assert h == g + missing, (name, y, g, h, missing)
        if h:
            assert (t, y - 1) in fixed, (t, y)
            if (t, y) not in fixed:
                assert h == g or y == 9 and vert((3, 3, 3), t) and h == 1
            fixed.add((t, y))
        if (t, y) in initial:
            assert missing == 1
            print("lowest", name, y, n, h, s, g)
        basic = y in (2, 6, 8, 12) and t == (y,) + (1,) * (sum(t) - y)
        proper = g - int(basic)
        e = s - int(basic)
        out = int(name == "GCC" and y == 12)
        inc = int(name == "FBBB" and y == 12)
        table[t, b, y] = n, r, h, s, s, proper, e, out, inc
    assert all((t, y) in fixed for t, _, y in rows)
    for name, y, n, w, h in [
        ("DD", 8, 6, 2, 2),
        ("CCC", 9, 11, 0, 1),
        ("IC", 12, 17, 4, 4),
        ("DCCA", 11, 67, 0, 1),
        ("FBBB", 12, 151, 1, 2),
    ]:
        t = shape(name)
        assert rows[t, 1, y][:2] == (n, h) and mult(t, "F4") == w
        print(
            name, "scalar slots", n, "incoming", rows[t, 1, y - 1][2], "Weyl", w, "H", h
        )
    moves = []
    for t, y in initial:
        if len(t) < 3:
            continue
        for r in range(1, t[2] - 1):
            v = tuple(i - r for i in t[:3]) + (2,) * r + t[3:]
            if y + 1 - r <= sum(v) and rows[v, 1, y + 1 - r][1]:
                moves.append((code(t), y, r, code(v)))
    assert moves == [("GCC", 12, 1, "FBBB")]
    print("Possible state shifts from the lowest generators", moves)
    return expand(here / "data", "F4", 27, (1,), table, write)


if __name__ == "__main__":
    verify(sys.argv[1:] == ["--record"])
