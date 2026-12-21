"""Length induction, page routes and signed native dimensions for G2."""

from collections import Counter
from itertools import zip_longest
from hashlib import sha256
import csv
import gzip
import io
import json
import sys

from run import HERE, code

sys.path.insert(0, str(HERE.parent / "frontier_20261220"))
from manifest import weights, level
from results import G_EXTRA

DATA = HERE / "data"
ARROWS = {"ECCAA": "DBBBAA", "FCCAA": "EBBBAA", "EDCAA": "DCBBAA"}
EXTRA = {"ECCAA": (14, 13), "FCCAA": (68, 67), "EDCAA": (71, 70), "EBBBB": (6, 5)}


def table():
    rows = json.loads(gzip.decompress((DATA / "g2-30.json.gz").read_bytes()))
    return {code(r["t"]): r for r in rows}


def vertical(s, t):
    return all(0 <= v - u <= 1 for u, v in zip_longest(s, t, fillvalue=0))


def shift(t, r):
    assert 0 < r <= t[2] - 2
    return [x - r for x in t[:3]] + [2] * r + t[3:]


def induction(rows):
    assert len(rows) == 424
    exact = Counter()
    arrows = {}
    seen = set()
    for name, v in rows.items():
        t = v["t"]
        H, S, P = v["H"], v["stable"], v["products"]
        assert len(H) == sum(t) + 1
        # Both unit-minor lower bounds are exact at a zero upper bound.
        fixed = {-1, len(H) - 1}
        for y, h in enumerate(H):
            assert h == v["C"][y] - v["ranks"][y] - v["ranks"][y - 1]
            if not h:
                fixed.update([y - 1, y])
        for y, h in enumerate(H):
            s, p = S[y], P[y]
            if y == 9:
                assert h == sum(vertical(src, t) for src in G_EXTRA)
                assert s == p == 0
                fixed.update([y - 1, y])
            if y == 10 and s < h:
                assert not H[9] and not H[11]
                assert (h, s) == EXTRA[name] and p == s
                seen.add(name)
            if y == 11:
                assert s == 0 and p == h
            elif y != 9:
                assert s == h or y == 10 and name in EXTRA
                assert p == s - int(
                    not t or y in (2, 6) and t == [y] + [1] * (sum(t) - y)
                )
            if y and h:
                entry = v["routes"]["1," + str(y)]
                used = entry.get("basic", 0)
                for parent, b, m, n, k, cols in entry.get("parents", []):
                    u = rows[code(parent)]
                    assert sum(parent) < sum(t) and b == 0
                    assert n in (1, 2, 6) and 0 <= k < 1 + int(n == 6)
                    assert m == y - (0 if n == 1 else n)
                    # No translation out of a non-generated parent can
                    # count as a stable witness.
                    bound = u["H"][m] if y == 11 else u["stable"][m]
                    assert cols and min(cols) >= 0 and max(cols) < bound
                    if y == 11:
                        assert (m, n) in ((9, 2), (11, 1))
                    used += len(cols)
                assert used == (h if y == 11 else s)
                assert y - 1 in fixed
                if y not in fixed:
                    assert used == h
                    fixed.add(y)
            if h > s:
                exact[y] += h - s
                for r in range(1, t[2] - 1):
                    target = code(shift(t, r))
                    if rows[target]["H"][y + 1 - r]:
                        arrows[name, y, r] = target
        assert fixed == set(range(-1, len(H)))
    assert seen == EXTRA.keys()
    assert arrows == {(a, 10, 1): b for a, b in ARROWS.items()}
    # Every parent lowering of DBBBAA is zero. Both nonzero raises
    # have direct independent columns in the product table.
    for src, parentpair in (("DBBBAA", ("EBBBAA", "DCBBAA")),):
        pred = {
            src[:i] + chr(ord(s) - 1) + src[i + 1 :]
            for i, s in enumerate(src)
            if i + 1 == len(src) or src[i + 1] != s
        }
        pred = {s.rstrip("@") for s in pred}
        assert pred == {"CBBBAA", "DBBAAA", "DBBBA"}
        assert not any(rows[s]["H"][10] for s in pred)
        for t in parentpair:
            assert any(
                code(a) == src and m == 10 and n == 1 and cols == [0]
                for a, _, m, n, _, cols in rows[t]["routes"]["1,10"]["parents"]
            )
    print(
        "All incident ranks by length induction, excess copies",
        sorted(exact.items()),
        "nonzero targets",
        arrows,
    )


def dimensions(rows):
    outgoing, incoming = Counter(), Counter()
    for src, dst in ARROWS.items():
        domain = weights(tuple(rows[src]["t"]))
        image = weights(tuple(rows[dst]["t"]))
        transformed = Counter()
        count = Counter()
        for (u, v, i, j, k), m in domain.items():
            q = u, v, i, j, k
            z = u + 1, v + 1, i - 1, j - 1, k - 1
            assert min(z) >= 0 and level(z) == level(q)
            transformed[z] += m
            if level(q) <= 30:
                outgoing[q, 10] += m
                incoming[z, 10] += m
                count[level(q)] += m
        assert transformed == image
        assert (
            count
            == {
                "ECCAA": {28: 18, 29: 108, 30: 270},
                "FCCAA": {30: 30},
                "EDCAA": {30: 24},
            }[src]
        )
        print(src, "->", dst, dict(sorted(count.items())))
    return incoming, outgoing


def pages(rows, record):
    incoming, outgoing = dimensions(rows)
    text = io.StringIO()
    w = csv.writer(text, lineterminator="\n")
    totals = Counter()
    positive = 0
    with gzip.open(DATA / "g2-30.csv.gz", "rt") as f:
        rd = csv.reader(f)
        w.writerow(
            next(rd)[:8]
            + [
                "classical",
                "d1_in",
                "d1_out",
                "survivors",
                "leading_generated",
                "outside_leading",
            ]
        )
        for line in rd:
            vals = list(map(int, line))
            j, u, v, a, b, c, y, e = vals[:8]
            h, s = vals[11:13]
            q = u, v, a, b, c
            i, o = incoming.pop((q, y), 0), outgoing.pop((q, y), 0)
            r = h - i - o
            assert r >= s - i >= 0 and e == 1 and j == level(q)
            w.writerow([*vals[:8], h, i, o, r, s - i, r - s + i])
            totals.update(
                classical=h,
                d1_in=i,
                d1_out=o,
                survivors=r,
                leading_generated=s - i,
                outside_leading=r - s + i,
            )
            positive += int(r > 0)
    assert not incoming and not outgoing
    assert list(totals.values()) == [6487600, 450, 450, 6486700, 6478299, 8401]
    path = DATA / "pages.csv.gz"
    data = text.getvalue().encode()
    if record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(path.name, sha256(data).hexdigest(), dict(totals), "nonzero", positive)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    r = table()
    induction(r)
    pages(r, "--write" in sys.argv)
