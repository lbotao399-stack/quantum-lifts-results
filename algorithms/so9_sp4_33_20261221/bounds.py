"""Check the Laurent product bounds without importing the rank programs."""

import csv
import gzip
from collections import Counter
from itertools import product
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
OLD = DATA.parent.parent / "so9_sp4_window_20261221/data"


def rows(name, folder=DATA):
    f = folder / name
    with gzip.open(f, "rt") if name.endswith(".gz") else f.open() as h:
        yield from csv.DictReader(h)


def strips(t):
    for delta in product((0, 1), repeat=len(t)):
        v = tuple(i - j for i, j in zip(t, delta))
        if tuple(sorted(v, reverse=True)) == v:
            yield tuple(i for i in v if i)


def levels(s):
    # Two vertical strips for the dotted labels, then the Weyl dimension in three flavours.
    t = tuple(ord(i) - 64 for i in s)
    z = Counter()
    for v in strips(t):
        for u in strips(v):
            j = 3 * sum(t) - sum(u)
            if len(u) <= 3 and j <= 33:
                i, k, m = u + (0,) * (3 - len(u))
                z[j] += (i - k + 1) * (k - m + 1) * (i - m + 2) // 2
    return z


def compare():
    for name in [
        "levels.csv",
        "native.csv.gz",
        "physical.csv.gz",
        "physical-magnetic.csv.gz",
        "physical-compact.csv.gz",
    ]:
        old = rows(name, OLD)
        early = (r for r in rows(name) if int(r["j"]) <= 31)
        count = 0
        for a, b in zip(old, early, strict=True):
            assert a == b, (name, a, b)
            count += 1
        print(name, "identical through 31", count)
    for kind in ["magnetic", "compact"]:
        reverse = []
        for row in rows("physical-" + kind + ".csv.gz"):
            v = tuple(map(int, row.values()))
            if v[-2] > v[-1]:
                reverse.append((v[:6], v[6], v[9], v[10], v[14], v[-2], v[-1]))
        assert reverse == (
            []
            if kind == "magnetic"
            else [((33, 11, 11, 11, 1, 2), 448, 27, 14, 407, 3, 2)]
        )
        print(kind, "reversals", reverse)


def totals(h):
    z = Counter()
    for (s, y), n in sorted(h.items()):
        for j, v in levels(s).items():
            z[j] += v * n
    return z


def group(g):
    outside = {}
    for r in rows("comparison.csv"):
        h = int(r[g + "_outside"])
        if h:
            key = r["shape"], int(r["Y"])
            assert key not in outside
            outside[key] = h
    for (s, y), h in sorted(outside.items()):
        print(g, s, y, h, dict(sorted(levels(s).items())))
    assert totals(outside) == Counter(
        {int(r["j"]): int(r[g + "_outside_stable_after"]) for r in rows("levels.csv")}
    )
    reachable = set()
    for r in rows("marked-shifts.csv"):
        if int(r[g + "_relations"]) and int(r[g + "_outside"]):
            reachable.add((r["target"], int(r["length"])))
    fixed = {k: n for k, n in outside.items() if k not in reachable}
    if g == "SO9":
        assert reachable == {("DCCBB", 12), ("CCCBBA", 12)}
        known = {}
    else:
        assert fixed == {("GCCAA", 12): 1}
        first = {
            (s, 11): 1 for s in "GBBB HBBB GCBB GBBBA HCBB GCCB HBBBA GCBBA".split()
        }
        second = {(s, 13): 1 for s in "IBBB GDBB HCBB HBBBA GCBBA".split()}
        known = first | second
        assert (totals(first).total(), totals(second).total()) == (5460, 1008)
        for s in "EBBBB ECBBB FBBBB EBBBBA".split():
            r = [
                x
                for x in rows("marked-shifts.csv")
                if x["target"] == s and x["length"] == "11"
            ]
            assert len(r) == 1 and r[0]["order"] == "1"
            fixed[s, 11] = 1
        assert reachable - known.keys() - fixed.keys() == {
            ("FEBB", 13),
            ("FDBBA", 13),
            ("EEBBA", 13),
            ("EDDB", 13),
            ("CBBBBB", 11),
        }
    assert not (fixed.keys() & known.keys())
    for k, n in (fixed | known).items():
        assert outside[k] == n
    low = totals(fixed)
    high = totals(outside) - totals(known)
    assert low.total() == 965 and high.total() == (1009 if g == "SO9" else 1249)
    print(g, "lower", dict(sorted(low.items())), low.total())
    print(g, "upper", dict(sorted(high.items())), high.total())
    return fixed


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    compare()
    B = group("SO9")
    C = group("Sp4")
    for (s, y), n in B.items():
        key = (
            (s, y)
            if s == "GCCAA"
            else ("".join(chr(ord(i) - 1) for i in s[:3]) + "B" + s[3:], y - 1)
        )
        assert levels(key[0]) == levels(s) and C.pop(key) == n
    assert not C
