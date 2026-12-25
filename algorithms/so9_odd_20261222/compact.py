"""Whole compact character at the registered physical charge, including every descendant."""

from collections import Counter
from itertools import permutations, product
from pathlib import Path
import csv, gzip, json, sys

ROOT = Path(__file__).resolve().parent
SO = ROOT.parent / "so9_window_20261221"
SP = ROOT / "symplectic"
OLD = ROOT.parent / "so9_sp4_33_20261221"
sys.path.insert(0, str(SO))
from audit import weights

if not __debug__:
    raise RuntimeError("enable assertions")


def shape(s):
    return tuple(ord(x) - 64 for x in s)


def code(t):
    return "".join(chr(x + 64) for x in t)


def table(f):
    return {tuple(r["t"]): r for r in json.load(gzip.open(f))}


def level(t):
    return 2 * sum(t) + sum(t[3:])


def pieri(t):
    k = 17 - sum(t)
    if not 0 <= k <= 4:
        return 0
    u = tuple(x - k for x in (7, 6, 4) if x > k)

    def two(a):
        if a < 0:
            return 0
        n = 0
        for d in product((0, 1), repeat=len(t)):
            if sum(d) != a:
                continue
            v = tuple(i - j for i, j in zip(t, d))
            if any(x < y for x, y in zip(v, v[1:])):
                continue
            if len(u) <= len(t) and all(
                x - y in (0, 1) for x, y in zip(v, u + (0,) * len(t))
            ):
                n += 1
        return n

    return two(k) - two(k - 1)


def weyl(t):
    k = 17 - sum(t)
    if not 0 <= k <= 4:
        return 0
    x = weights(t)
    ans = 0
    for p in permutations(range(3)):
        a = tuple(h - k + p[i] - i for i, h in enumerate((7, 6, 4)))
        sign = (-1) ** sum(i > j for l, i in enumerate(p) for j in p[l + 1 :])
        ans += sign * (x.get(a + (k, k), 0) - x.get(a + (k + 1, k - 1), 0))
    return ans


def spectra():
    so = table(SO / "data/so9.json.gz")
    sp = table(SP / "data/sp4.json.gz")
    g, f, e = map(shape, ("GFD", "FECB", "EDBBB"))
    # The three new diagrams.  The finite GFD counts are fixed by the ideal calculation.
    so[g] = {"H": [0] * 18, "stable_image": [0] * 18}
    for y, h, n in [(10, 11, 0), (12, 165, 2), (14, 303, 3), (16, 42, 0)]:
        so[g]["H"][y] = h + n
        so[g]["stable_image"][y] = h
    out = Counter()
    into = Counter()

    def add(t, u, y, h):
        assert t[2] >= 3 and u == tuple(i - 1 for i in t[:3]) + (2,) + t[3:]
        assert level(t) == level(u)
        assert not out[t, y]
        out[t, y] = h
        into[u, y] += h

    for r in csv.DictReader((OLD / "data/first.csv").open()):
        add(shape(r["source"]), shape(r["target"]), int(r["length"]), int(r["rank"]))
    for y, a, b in [(12, 2, 7), (14, 3, 1)]:
        add(g, f, y, a)
        add(f, e, y, b)
    so[g]["stable"] = sp[g]["stable"]
    assert so[g]["stable"] == [0] * 10 + [11, 0, 166, 0, 403, 0, 144, 0]
    return so, sp, out, into


def test():
    so, sp, out, into = spectra()
    g, f, e = map(shape, ("GFD", "FECB", "EDBBB"))
    stats = Counter()
    contributions = Counter()
    levels = Counter()
    new = set()
    for t, v in sp.items():
        z = pieri(t)
        assert z == weyl(t) and z >= 0, (code(t), z, weyl(t))
        if not z:
            continue
        assert t in so
        if level(t) == 34:
            new.add(t)
        else:
            assert level(t) < 34
        levels[17 - sum(t)] += z
        for y, h in enumerate(v["H"]):
            w = so[t]
            a = w["H"][y]
            r = out[t, y]
            b = into[t, y]
            after = a - r - b
            assert 0 <= r <= a - w["stable_image"][y] and 0 <= b <= w["stable_image"][y]
            jl = sum(t) - y
            if after or h or a:
                for key, dim in [
                    ("classical", a),
                    ("out", r),
                    ("in", b),
                    ("after", after),
                    ("other", h),
                ]:
                    stats[jl, key] += z * dim
                if h != after:
                    contributions[code(t), y] = z * (after - h)
            if level(t) == 34 and t[2] >= 3:
                assert a - w["stable_image"][y] == r
    assert new == {g, f, e}
    print("Taylor multiplicities by equal dotted count", sorted(levels.items()))
    print("SO9 less Sp4 by individual diagram after d1", sorted(contributions.items()))
    print("2JL SO9_classical d1_out d1_in SO9_surviving Sp4_surviving")
    for jl in sorted({i for i, k in stats}):
        row = [stats[jl, k] for k in ("classical", "out", "in", "after", "other")]
        print(jl, *row)
        assert row[0] - row[1] - row[2] == row[3] == row[4]
        assert row[1] == stats[jl - 1, "in"]
    assert len(contributions) == 19
    assert {a: b for a, b in contributions.items() if level(shape(a[0])) == 34} == {
        ("GFD", 14): 1,
        ("FECB", 13): -1,
        ("FECB", 14): 1,
        ("EDBBB", 13): -1,
    }
    for k in ("classical", "out", "in", "after", "other"):
        print(k, sum(q for (u, key), q in stats.items() if key == k))
    assert [
        sum(n for (j, s), n in stats.items() if k == s)
        for k in ("classical", "out", "in", "after", "other")
    ] == [30769, 142, 142, 30485, 30485]
    print("compact top dimension", 2 * 3 * 5 // 2)


if __name__ == "__main__":
    test()
