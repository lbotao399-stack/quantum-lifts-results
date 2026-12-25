"""Reconstruct the entire quotient character from the six pairs and two dot strips."""

from collections import Counter
import csv
import gzip
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
OTHER = HERE.parent / "so9_sp4_33_20261221" / "data"
PAIRS = (
    ("FCCB", "EBBBB", 11, 420),
    ("GCCB", "FBBBB", 11, 105),
    ("FDCB", "ECBBB", 11, 105),
    ("FCCBA", "EBBBBA", 11, 20),
    ("GCCAA", "GCCAA", 12, 315),
    ("DCCBB", "CBBBBB", 11, 21),
)


def vertical(t):
    for d in product((0, 1), repeat=len(t)):
        v = tuple(i - k for i, k in zip(t, d))
        if all(i >= j for i, j in zip(v, v[1:])):
            yield tuple(x for x in v if x), sum(d)


def character(t, y):
    out = Counter()
    for m, a in vertical(tuple(ord(i) - 64 for i in t)):
        for v, b in vertical(m):
            if len(v) > 3:
                continue
            n = sum(v)
            j = 2 * n + 3 * (a + b)
            if j > 33:
                continue
            L = n + a + b - y
            i, k, low = v + (0,) * (3 - len(v))
            # Interlacing rows of lengths two and one give the three weights.
            for r in range(k, i + 1):
                for s in range(low, k + 1):
                    for x in range(s, r + 1):
                        q = [2 * z + y - n for z in (x, r + s - x, n - r - s)]
                        out[j, j - L, *q, L, a - b] += 1
    return out


def rows(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as f:
        yield from csv.DictReader(f)


def check():
    common = Counter()
    for s, t, y, h in PAIRS:
        q = character(s, 12)
        assert q == character(t, y) and q.total() == h
        common.update(q)
        print(s, t, len(q), h)
    gains = {"SO9": Counter(), "Sp4": Counter()}
    for a in rows(DATA / "gains.csv"):
        z = character(a["target"], int(a["length"]))
        r = int(a["valuation"])
        assert z == character(a["source"], int(a["Y"]))
        assert int(a["total"]) == z.total()
        assert int(a["Y"]) == int(a["length"]) + r
        assert r == (2 if a["group"] == "SO9" else 1)
        gains[a["group"]].update(z)
    assert [g.total() for g in gains.values()] == [23, 6731]
    assert common.total() == 986
    v = set()
    a = rows(OTHER / "physical.csv.gz")
    b = rows(DATA / "physical.csv.gz")
    for old, new in zip(a, b, strict=True):
        k = tuple(map(int, list(new.values())[:7]))
        assert k == tuple(map(int, list(old.values())[:7])) and k not in v
        v.add(k)
        n, r = int(new["survivors"]), int(new["Laurent_rank"])
        assert n - r == int(new["quotient"]) == common[k]
        assert int(new["input"]) - r == int(new["relations"])
        for group, g in gains.items():
            assert n == int(old[group + "_after"])
            assert common[k] + g[k] == int(old[group + "_outside_stable_after"])
            assert r - g[k] == int(new[group + "_leading"])
            assert g[k] == int(
                new[group + ("_double" if group == "SO9" else "_simple")]
            )
    assert set(common).union(*gains.values()) <= v
    assert len(v) == 79579
    print("verified positions", len(v), "quotient support", len(common))
    print(
        "orthogonal double",
        gains["SO9"].total(),
        "symplectic simple",
        gains["Sp4"].total(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError
    check()
