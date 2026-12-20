"""Independent native characters, signs, ranks, products and derivative quotients."""

from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import sys

from native_counts import DATA, cochain, decompose, decompositions


def complete(group, cap):
    stem = f"{group.lower()}-{cap}"
    raw = gzip.decompress((DATA / (stem + ".json.gz")).read_bytes())
    csvdata = gzip.decompress((DATA / (stem + ".csv.gz")).read_bytes())
    summary = json.loads((DATA / (stem + "-summary.json")).read_bytes())
    check = json.loads((DATA / (stem + "-239.json")).read_bytes())
    print(
        "Taylor and native SHA256",
        hashlib.sha256(raw).hexdigest(),
        hashlib.sha256(csvdata).hexdigest(),
    )
    rows = {tuple(r["t"]): r for r in json.loads(raw)}
    alt = {tuple(r["t"]): r for r in check}
    assert len(rows) == len(json.loads(raw)) == summary["diagrams"]
    assert len(alt) == len(check)
    state = defaultdict(lambda: [0] * 4)
    seen = set()
    contributions = 0
    g2 = group == "G2"
    signs = [1] if g2 else [1, -1]
    if g2:
        assert cap == 25 and len(rows) == 207 and rows.keys() == alt.keys()
        for t, v in [
            ((5, 2, 2, 2), (472, 322, 149, 7)),
            ((4, 3, 2, 2), (790, 549, 240, 10)),
        ]:
            r = rows[t]
            assert (r["C"][9], r["ranks"][8], r["ranks"][9], r["stable"][8]) == v
            assert r["H"][7:11] == [0, v[-1], 1, 0]
    else:
        from verify_su import verify, finite

        verify(rows, alt)
    for d in range(cap // 2 + 1):
        for t in decompositions(d):
            weights = decompose(t, cap)
            if not weights:
                assert t not in rows
                continue
            seen.add(t)
            item = rows[t]
            if t in alt:
                other = alt[t]
                assert all(item[k] == other[k] for k in ("H", "stable", "ranks"))
                assert (item["C"] if g2 else list(map(sum, item["C"]))) == other["C"]
            for key in ("C", "ranks", "H", "stable", "products"):
                assert len(item[key]) == d + 1
            for y in range(d + 1):
                h, s, p = [item[k][y] for k in ("H", "stable", "products")]
                assert 0 <= s <= h and 0 <= p <= h
                if g2:
                    n, r = item["C"][y], item["ranks"][y]
                    assert (
                        h == n - r - item["ranks"][y - 1]
                        and min(r, n) >= 0
                        and not item["ranks"][-1]
                    )
                    assert h - s == int(y == 9 and t in {(5, 2, 2, 2), (4, 3, 2, 2)})
                    assert not (s and y % 2)
                    assert p == s - int(
                        not t or y in (2, 6) and t == (y,) + (1,) * (d - y)
                    )
                    block = {1: (n, h, s, p)}
                else:
                    block = {}
                    for i in (0, 1):
                        z = item["opposite"][y]
                        m = h - z if i == y % 2 else z
                        c = item["C"][y][i]
                        r = item["rank_by_sign"][y][i]
                        assert (
                            m == c - r - item["rank_by_sign"][y - 1][i]
                            and min(m, r) >= 0
                        )
                        assert not item["rank_by_sign"][-1][i]
                        block[(-1) ** i] = (
                            c,
                            m,
                            s if i == y % 2 else 0,
                            item["proper_by_sign"][y][i],
                        )
                    assert sum(item["rank_by_sign"][y]) == item["ranks"][y]
                    assert sum(item["proper_by_sign"][y]) == p
                for e, (n, x, v, b) in block.items():
                    assert n >= x >= v >= 0 and x >= b >= 0
                    if n:
                        for q, f in weights.items():
                            k = state[q, y, e]
                            k[0] += n * f
                            k[1] += x * f
                            k[2] += v * f
                            k[3] += b * f
                        contributions += len(weights)
    assert seen == rows.keys() and alt.keys() <= seen
    expected = set()
    for u in range(cap // 3 + 1):
        for v in range((cap - 3 * u) // 3 + 1):
            rem = (cap - 3 * (u + v)) // 2
            for i in range(rem + 1):
                for j in range(rem - i + 1):
                    for k in range(rem - i - j + 1):
                        q = u, v, i, j, k
                        for y in range(sum(q) + 1):
                            for e in signs:
                                expected.add((q, y, e))
    totals = defaultdict(Counter)
    positive = Counter()
    native = csv.reader(csvdata.decode().splitlines())
    header = next(native)
    last = {}
    count = 0
    empty = (0, 0, 0, 0)
    for raw in native:
        values = list(map(int, raw))
        l, u, v, i, j, k, y, e, n, r, s, h, stable, p, t, ts, tp, ex, un, m, z = values[
            :21
        ]
        q = u, v, i, j, k
        expected.remove((q, y, e))
        assert l == 2 * sum(q) + u + v and e in signs
        canonical = tuple(sorted(q[:2]) + sorted(q[2:]))
        if g2:
            assert n == cochain(y, canonical)
        else:
            assert n == finite(y, canonical, e)
            assert values[21] - values[22] == n and values[22] >= 0
        assert (
            state.get((q, y, e), empty) == [n, h, stable, p]
            or not n
            and h == stable == p == 0
            and (q, y, e) not in state
        )
        assert h == n - r - s and min(r, s) >= 0
        assert last.get((q, e), 0) == r
        last[q, e] = s
        if y == sum(q):
            assert s == 0
        a = [0, 0, 0]
        for x, w in [(1, 0), (0, 1), (1, 1)]:
            q0 = (u - x, v - w, i, j, k)
            if any(q0) and min(q0) >= 0:
                for index, value in enumerate(state.get((q0, y, e), empty)[1:]):
                    a[index] += (-1) ** (x * w) * value
        assert a == [t, ts, tp] and h >= t >= max(ts, tp) >= 0
        assert (
            ex == h - stable
            and un == h - p
            and m == un - t + tp >= 0
            and z == ex - t + ts >= 0
        )
        totals[l].update(dict(zip(header[8:], values[8:], strict=True)))
        totals[l].update(
            blocks=1, nonzero_cochain_blocks=int(n > 0), nonzero_blocks=int(h > 0)
        )
        positive[q] += h
        count += 1
    assert not expected
    for q, v in positive.items():
        totals[2 * sum(q) + sum(q[:2])].update(charges=1, nonzero_charges=int(v > 0))
    assert set(totals) == set(range(cap + 1)) - {1}
    assert len(summary["levels"]) == cap + 1 and not summary["levels"][1]
    assert all(totals[l] == Counter(t) for l, t in enumerate(summary["levels"]))
    assert sum(totals.values(), Counter()) == Counter(summary["totals"])
    print(
        group,
        len(seen),
        "diagrams",
        contributions,
        "weight contributions",
        len(positive),
        "charges",
        count,
        "blocks",
        sum(positive.values()),
        "classes",
    )
    print("NATIVE WEYL DENOMINATOR, WEIGHTS, RANKS AND QUOTIENTS PASSED")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    complete(sys.argv[1], int(sys.argv[2]))
