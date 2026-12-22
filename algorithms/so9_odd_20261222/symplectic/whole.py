"""Bounds and checks for all Sp(4) entries through level 34."""

from pathlib import Path
from collections import Counter
import os, sys
from prepare import ROOT
from verify_extra import DEGREE13, KERNEL12, KERNEL14, MULTIPLES
from dimensions import read, code, hooks, expand

DATA = Path(os.environ["WINDOW_OUTPUT"])
ODD = {"GCCAA", "HCCAA", "GDCAA"}
LOSS12 = KERNEL12 | set("DBBBBB CCBBBB GBBBAA FCBBB ECCBB HCCB".split())
LOSS14 = Counter({s: 1 for s in KERNEL14})
for k, words in [
    (1, "JBBB FFBB FECB FDDB EEDB"),
    (2, "GBBBB FCBBB EDBBB HCCB GDCB"),
    (3, "ICBB HDBB GEBB"),
]:
    LOSS14.update({s: k for s in words.split()})


def kernel(s, y):
    if y == 12:
        return int(s in LOSS12)
    if y == 13:
        return int(s in ODD)
    if y == 14:
        return LOSS14[s]
    return 0


def vertical(t, u):
    return len(t) <= len(u) and all(
        x - y in (0, 1) for x, y in zip(u, t + (0,) * len(u))
    )


def horizontal(t, u):
    return (
        len(t) <= len(u) <= len(t) + 1
        and all(x >= y for x, y in zip(u, t))
        and all(x >= y for x, y in zip(t, u[1:]))
    )


def mixed(s, y):
    if y != 13:
        return 0
    if s in MULTIPLES:
        return 1
    return {
        "GBBBB": 2,
        "FCBBB": 1,
        "EDBBB": 1,
        "JBBB": 1,
        "ICBB": 3,
        "HDBB": 3,
        "HCCB": 2,
        "GDCB": 2,
        "GEBB": 1,
    }.get(s, 0)


def seed(s, y):
    if y == 11:
        return int(s in DEGREE13)
    if y == 12:
        return int(s == "GCCAA")
    if y == 13:
        return int(s in KERNEL14 - MULTIPLES or s in ("FCBBB", "EDBBB", "GEBB"))
    return 0


def products(checks, process):
    ranks = {}
    for line in process(["./products"]).splitlines():
        tag, s, *v = line.split()
        if tag == "op":
            i, h, k, _, c, n = map(int, v)
            assert checks[read(s)]["operation"][i][1:] == [k, c, n]
            continue
        assert tag == "delete"
        h, l, n, k = map(int, v)
        t = read(s)
        assert l == checks[t]["operation"][sum(t) - 14][0]
        assert k == n
        ranks[s] = k
        print(line)
    expected = set()
    for t in checks:
        s = code(t)
        if 2 * sum(t) + sum(t[3:]) != 34:
            continue
        B = sum(horizontal(read(u), t) for u in LOSS12 if sum(read(u)) + 2 == sum(t))
        if B:
            expected.add(s)
        assert B == ranks.get(s, 0)
        BA = 0
        for u in DEGREE13:
            v = read(u)
            if sum(v) + 3 != sum(t):
                continue
            BA += sum(
                horizontal(v, w) and vertical(w, t) and sum(w) == sum(v) + 2
                for w in checks
            ) - horizontal(v, t)
        assert B + BA == mixed(s, 13)
        if BA:
            assert BA == 1 and s in ("ICBB", "HDBB", "GDCB", "HCCB")
    assert expected == set(ranks) and len(expected) == 9


def double_pair(process):
    for y, s, counts in [
        (12, "CCBBBB", [2, 2, 1, 1, 23]),
        (14, "EEDB", [25, 25, 6, 1, 345]),
    ]:
        lines = process(["./mixed", "scalar.tab", "part1", y, s]).splitlines()
        for l in lines[:-1]:
            v = l.split()
            assert v[0] == "input" and v[7] == v[9]
        tag, t, *v = lines[-1].split()
        assert tag == "mixed2" and s == t and list(map(int, v[:-1])) == counts
        print("additional joint rank", y, s, *counts)


def pure(p, a, b, checks, process):
    shapes = sorted(
        code(t)
        for (t, i), n in b.items()
        if i == 0 and n and sum(t) == 16 and sum(t[3:]) == 2
    )
    assert len(shapes) == 12
    bounds = Counter()
    selected = {}
    for line in process(["./select", *shapes]).splitlines():
        tag, s, *v = line.split()
        if tag == "circle":
            w, r, h = v
            t = read(r)
            assert int(h) == checks[t]["one"][1][2]
            bounds[s] += a[t, 1]
        elif tag == "op":
            t = read(s)
            i, h, k, _, c, n = map(int, v)
            assert checks[t]["operation"][i] == [a[t, i], k, c, n]
        else:
            assert tag == "select"
            n, m, r, h, k, j, u = map(int, v)
            t = read(s)
            assert (
                n == j + r + k
                and m >= r == bounds[s]
                and k == checks[t]["operation"][2][1]
            )
            selected[s] = list(map(int, v))
            print(line)
    assert sorted(selected) == shapes
    for line in process(["./transfer", *shapes]).splitlines():
        tag, s, *v = line.split()
        n, r, h, control, m, z = map(int, v)
        assert tag == "transfer" and n == selected[s][5] and h == b[read(s), 0]
        checks[read(s)]["transfer"] = selected.pop(s) + [r, h]
        print(line)
    assert not selected
    # All pure input shapes for the degree-17 calculation already have full
    # one-pair projection. No fourth row of width two can disappear.
    targets = sorted(
        code(t) for (t, i), n in b.items() if i == 1 and n and sum(t) == 17
    )
    assert len(targets) == 10
    two = hooks({(t, i + 2): n for (t, i), n in b.items()})
    script = Path(__file__).resolve().parent / "two.py"
    Path("in" + p).write_text(process([sys.executable, "-B", script, p]))
    hit = set()
    for line in process(["./rotate", *targets]).splitlines():
        tag, s, *v = line.split()
        t = read(s)
        i, h, k, u, r, n = map(int, v)
        assert tag == "op" and i == 1 and h == k == b[t, 1] and u == r == two[t, 2, 1]
        hit.add(s)
        checks[t]["pure_operation"] = [k, r, n]
        print("two-pair", line)
    assert sorted(hit) == targets
    assert sum(two[t, 2, 1] for t in checks if sum(t) == 17) == 4


def filtration(a, b, checks):
    totals = Counter()
    for base, shift in ((a, 0), (b, 2)):
        for (t, i, q), n in hooks(
            {(t, i + shift): k for (t, i), k in base.items()}
        ).items():
            if n:
                totals[sum(t) - i - q, q] += n
    assert sorted(totals.items()) == sorted(
        {
            (10, 0): 132,
            (12, 0): 1088,
            (12, 1): 1069,
            (12, 2): 714,
            (12, 3): 189,
            (12, 4): 12,
            (13, 0): 3,
            (14, 0): 3170,
            (14, 1): 4346,
            (14, 2): 1653,
            (14, 3): 78,
            (16, 0): 2587,
            (16, 1): 1598,
        }.items()
    )
    print("after crossing by length and closed excess", sorted(totals.items()))
    low = {read(x) for x in ("HCC", "HDAA")}
    assert {(t, i): n for (t, i), n in b.items() if n and sum(t) - i - 2 == 12} == {
        (t, sum(t) - 14): sum(vertical(s, t) for s in low)
        for t in checks
        if any(vertical(s, t) for s in low)
    }
    # Outside the top level, each hook coefficient can be raised from an
    # actual lift. Check every shortfall in the one-hook step.
    short = set()
    for (t, i, q), n in hooks(a).items():
        if q == 1 and n and checks[t]["operation"].get(i + 1, [0] * 4)[2] < n:
            assert 2 * sum(t) + sum(t[3:]) == 34
            short.add(code(t))
    assert short == set("ICBB HDBB HCCB GDCB FDDB EEDB DBBBBB CCBBBB".split())
    # Four letters of positive factors are possible only on a length-ten base.
    types = Counter()
    for (t, i), n in a.items():
        if not n:
            continue
        for k in range(4, 18 - sum(t), 2):
            for q in range(2, 18 - sum(t) - k):
                for u, h in expand(t, q, k):
                    types[sum(t) - i, i, k, q] += n * h
                    if i:
                        assert len(t) <= 3 and len(u) <= 3
    assert types == {(10, 0, 4, 2): 549, (10, 0, 4, 3): 78, (10, 1, 4, 2): 308}
    print("length and excess of base and positive factors", sorted(types.items()))

    def size(t):
        x, y, z = t + (0,) * (3 - len(t))
        return (x - y + 1) * (y - z + 1) * (x - z + 2) // 2

    assert (
        sum(
            n * size(t)
            for (t, i), n in a.items()
            if len(t) <= 3 and sum(t) == 11 and i == 1
        )
        == 678
    )
    assert (
        sum(
            n * size(t)
            for (t, i), n in a.items()
            if len(t) <= 3 and sum(t) == 10 and i == 0
        )
        == 756 // 3
    )
    for (t, i), n in b.items():
        if n and i == 0 and sum(t) == 16 and sum(t[3:]) <= 1:
            assert not kernel(code(t), 14)
            assert checks[t]["operation"][2][0] == checks[t]["operation"][2][1]


def verify(p, D, ideal, a, b, checks, process):
    filtration(a, b, checks)
    one = hooks(a)
    diag = Counter({((), 0): 1})
    for line in (DATA / "cartan.txt").read_text().splitlines():
        s, y, h, n = line.split()
        assert (read(s), int(y)) not in diag and int(h) >= int(n) >= 0
        diag[read(s), int(y)] = int(n)
    assert len(diag) == 2219
    above = {}
    for t, x in D.items():
        s = code(t)
        for y, h in enumerate(x["stable"]):
            e = kernel(s, y)
            m = h - ideal[t, y] + e - diag[t, y]
            assert m >= 0
            if m:
                above[s, y] = m
            if 2 * sum(t) + sum(t[3:]) < 34 or y % 2:
                continue
            i = sum(t) - y
            if not i:
                assert not e
                continue
            h, k, r, n = checks[t]["operation"].get(i, [0, 0, 0, 0])
            assert h == a[t, i]
            extra = int((s, y) in [("CCBBBB", 12), ("EEDB", 14)])
            assert h - k + one[t, i - 1, 1] - r - extra == e, (
                s,
                y,
                h,
                k,
                one[t, i - 1, 1],
                r,
                e,
            )
    assert above == {(s, 14): 1 for s in ["FEE", "EEEA", "GEE", "FFE"]}
    assert set(LOSS12) == {
        code(t) for t in checks for s in DEGREE13 if vertical(read(s), t)
    }
    assert ODD == {code(t) for t in checks if vertical(read("GCCAA"), t)}
    # Only the degree-15 trial shapes are needed here. Check the newly
    # reached terms before overwriting the insertion table for the other pair.
    print("diagonal shortfalls", sorted(above))
    double_pair(process)
    products(checks, process)
    pure(p, a, b, checks, process)
    return checks
