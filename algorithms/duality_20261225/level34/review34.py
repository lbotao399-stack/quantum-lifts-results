"""Expand directly to compact characters with the two-letter skew formula.

No import of the Taylor weight recursion or of either magnetic rank algorithm.
"""

from collections import Counter, defaultdict
from functools import cache
import csv
import gzip
from itertools import product
from data34 import B, C, HERE, MARKED, PREVIOUS, level, name, rows

DATA = HERE / "data"


def positions(j):
    # Choose the total dot number, two arbitrary flavour entries and the
    # positive dot number, then vary the whole allowed excess.
    return {
        (j, j - e, 2 * x + h - e, 2 * y + h - e, 2 * (n - x - y) + h - e, e, 2 * k - h)
        for h in range(j // 3 + 1)
        if (j - 3 * h) % 2 == 0
        for n in [(j - 3 * h) // 2]
        for x in range(n + 1)
        for y in range(n - x + 1)
        for k in range(h + 1)
        for e in range(n + h + 1)
    }


def integers(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as f:
        q = csv.reader(f)
        next(q)
        for s in q:
            yield tuple(map(int, s))


@cache
def compact(t):
    result = {}
    top = t + (0,) * 3
    for x, y, z in product(*(range(max(0, n - 2), n + 1) for n in top[:3])):
        if not x >= y >= z:
            continue
        v = (x, y, z) + (0,) * len(t)
        h = sum(t) - x - y - z
        j = 2 * sum(t) + h
        if j > 34:
            continue
        sizes = Counter()
        # In the transposed skew shape a column of two is forced to be
        # (1,2). The other boxes can be filled independently in each row.
        for i, m in enumerate(t):
            if m - v[i] == 1:
                sizes[m] += 1
            else:
                assert m - v[i] in (0, 2)
        char = Counter({0: 1})
        for n in sizes.values():
            q = Counter()
            for a, b in char.items():
                for r in range(-n, n + 1, 2):
                    q[a + r] += b
            char = q
        for r in range(h, -1, -2):
            k = char[r] - char[r + 2]
            assert k >= 0
            if k:
                label = (j, 2 * x + h, 2 * y + h, 2 * z + h, r)
                assert label not in result
                result[label] = k
    return result


def compact_table():
    first = Counter()
    incoming = Counter()
    for v in rows(PREVIOUS / "first.csv"):
        y, k = int(v["length"]), int(v["rank"])
        first[v["source"], y] += k
        incoming[v["target"], y] += k
    gains = Counter()
    for v in rows(DATA / "gains.csv"):
        g, s, y, p = v["group"], v["input"], int(v["Y"]), int(v["order"])
        gains[g, s, y, p] += int(v["multiplicity"])
    mult = defaultdict(lambda: [0] * 16)
    new = {(r["shape"], int(r["Y"])): r for r in rows(DATA / "new.csv")}
    for t, d in C.items():
        s = name(t)
        for y, k in enumerate(d["stable"]):
            if level(t) < 34:
                b = B[t]["H"][y]
                out, arr = first[s, y], incoming[s, y]
                a = B[t]["stable_image"][y] - arr
            else:
                w = new.get((s, y))
                if w is None:
                    assert not k and not d["H"][y]
                    continue
                b, out, arr, a = (
                    int(w[k])
                    for k in ("SO9_classical", "first_out", "first_in", "SO9_leading")
                )
            c = d["H"][y]
            f = d["stable_image"][y]
            r, l, m = (
                gains["SO9", s, y, 1],
                gains["SO9", s, y, 2],
                gains["Sp4", s, y, 1],
            )
            h = a + r + l
            assert h == f + m
            if not (b or c or k):
                continue
            for label, n in compact(t).items():
                u = mult[label + (sum(t) - y,)]
                for i, x in enumerate(
                    (k, b, out, arr, c, a, f, r, l, m, b - arr - out, h, k - h)
                ):
                    u[i] += x * n
    for label, u in mult.items():
        assert u[10] == u[4] and min(u) >= 0
        u[13] = u[10] - u[11]
        u[14] = int(label in ((34, 18, 8, 8, 0, 2), (34, 16, 10, 8, 0, 2)))
        u[15] = u[13] - u[14]
        assert min(u) >= 0
    assert {k: tuple(v) for k, v in mult.items() if k[0] == 34} == {
        r[:6]: r[6:] for r in integers(DATA / "compact.csv")
    }
    return mult


def main():
    a = compact_table()
    global_count = Counter()
    indices = Counter()
    q = defaultdict(lambda: [0] * 16)
    for (j, x, y, z, r, e), v in a.items():
        dim = (x - y + 2) * (x - z + 4) * (y - z + 2) * (r + 1)
        assert dim % 16 == 0
        dim //= 16
        global_count[j] += dim * v[10]
        # GT patterns for ordinary three-flavour and spin representations.
        for i in range(y, x + 1, 2):
            for k in range(z, y + 1, 2):
                for u in range(k, i + 1, 2):
                    for d in range(-r, r + 1, 2):
                        h = (
                            j,
                            j - e,
                            u - e,
                            i + k - u - e,
                            x + y + z - i - k - e,
                            e,
                            d,
                        )
                        w = q[h]
                        for c, b in enumerate(v):
                            w[c] += b
    new = {r[:7]: r[7:] for r in integers(DATA / "physical.csv.gz")}
    old = {r[:7]: r[7:] for r in integers(MARKED / "data/physical.csv.gz")}
    assert set(new) == positions(34)
    assert set(old) == set().union(*(positions(j) for j in range(34)))
    assert set(q) <= set(old) | set(new)
    for p, w in old.items():
        assert tuple(q[p][i] for i in (0, 10, 5, 6, 8, 9, 11, 12, 13)) == w
    for p, w in new.items():
        assert tuple(q[p]) == w
    for row in integers(DATA / "levels.csv"):
        j, n, support, cm, lm, sm, *v = row
        values = [q[k] for k in positions(j)]
        assert len(values) == n and sum(bool(v[10]) for v in values) == support
        assert tuple(map(sum, zip(*values))) == tuple(v[:16])
        assert v[10] == global_count[j]
        assert sum(w[1] != w[4] for w in values) == cm
        assert sum(w[5] != w[6] for w in values) == lm
        assert sum(w[5] + w[7] != w[6] + w[9] for w in values) == sm
    for (j, en, x, y, z, e, r), w in q.items():
        label = (j, x + e, y + e, z + e, r)
        indices[label] += (-1) ** (e + r) * (w[1] - w[4])
    assert not any(indices.values())
    print("compact rows", len(a), "at 34", sum(k[0] == 34 for k in a))
    print("positions", len(q), "at 34", len(new))
    print(
        "index labels",
        len(indices),
        "different",
        sum(bool(x) for x in indices.values()),
    )
    print(
        "positive quotient positions",
        sum(w[13] > 0 for w in q.values()),
        "at 34",
        sum(w[13] > 0 for w in new.values()),
    )
    print("largest quotient at 34", max(w[13] for w in new.values()))
    m = max(v[13] for v in new.values())
    print("maximum positions", sorted(p for p, w in new.items() if w[13] == m)[:5])
    print("Weyl dimensions", global_count[34], global_count.total())


if __name__ == "__main__":
    main()
