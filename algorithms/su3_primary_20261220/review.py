"""Read all native rows. Use Weyl denominators and the inverse character of the lowering module."""

from itertools import permutations, product
import csv
import gzip
import functools
from collections import Counter
from pathlib import Path
import json
import hashlib

here = Path(__file__).resolve().parent
root = here.parent
assert (
    hashlib.sha256(
        (root / "su_windows_20261220/data/su3.csv.gz").read_bytes()
    ).hexdigest()
    == "1810d98a1ff8333b060a2978216a788d202c4ee15fa8fbdad83ebb21ca415344"
)


def weights():
    with gzip.open(root / "su_windows_20261220/data/su3.csv.gz", "rt") as f:
        for a in csv.reader(f):
            if a[0] == "N":
                continue
            yield tuple(map(int, a))


H = {
    (p, q, i, j, k, Y, C): (F, A, B, h, s, P)
    for N, lev, p, q, i, j, k, Y, C, D, F, rel, A, B, h, s, P, *_ in weights()
}


def epsilon(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])


def compact(t, y, c=-1):
    values = [0] * 6
    for u in permutations(range(2)):
        for v in permutations(range(3)):
            w = tuple(i + k - r for i, k, r in zip(t, u + v, (0, 1, 0, 1, 2)))
            if w + (y, c) in H:
                values = [
                    s + epsilon(u) * epsilon(v) * x
                    for s, x in zip(values, H[w + (y, c)])
                ]
    return values


@functools.lru_cache(None)
def unshift(t, y, c):
    p, q, i, j, k = t
    if min(t) < 0:
        return (0, 0)
    h, s = H.get(t + (y, c), (0,) * 6)[3:5]
    for mask in range(1, 8):
        w = tuple(x - ((mask >> m) & 1) for m, x in enumerate(t[2:]))
        a, b = unshift((p, q, *w), y, c)
        h -= a
        s -= b
    return h, s


def prim(t, y, c=-1):
    h = s = 0
    for u in permutations(range(2)):
        for v in permutations(range(3)):
            w = tuple(i + k - r for i, k, r in zip(t, u + v, (0, 1, 0, 1, 2)))
            p, q = w[:2]
            for m in product(range(p + 1), repeat=3):
                if sum(m) > p:
                    continue
                for n in product(range(q + 1), repeat=3):
                    if sum(n) > q:
                        continue
                    wx = tuple(i + k + r for i, k, r in zip(w[2:], m, n))
                    for dp, dq in product(range(2), repeat=2):
                        a, b = unshift((p - sum(m) - dp, q - sum(n) - dq, *wx), y, c)
                        e = (
                            epsilon(u)
                            * epsilon(v)
                            * (-1) ** (dp + dq + sum(m) + sum(n))
                        )
                        h += e * a
                        s += e * b
    return h, s


def check_excess():
    # Full Kac character times all allowed Taylor descendants of the two seeds.
    # Compact dimensions are 1 for the first and 10 for the second.
    expected = Counter()
    for Y in (7, 10):
        for i in range(4 if Y == 10 else 1):
            for j in range(4 - i if Y == 10 else 1):
                base = (
                    (0, 0, 4 + i, 4 + j, 4 + 3 - i - j) if Y == 10 else (2, 2, 2, 2, 2)
                )
                for mask in range(64):
                    p, q, *t = base
                    for r in range(6):
                        if mask & (1 << r):
                            t[r % 3] -= 1
                            p += r < 3
                            q += r >= 3
                    for v in product(range(2), repeat=3):
                        f = tuple(x + y for x, y in zip(t, v))
                        for a, b in product(range(3), repeat=2):
                            if 3 * (p + q + a + b) + 2 * sum(f) <= 30:
                                expected[p + a, q + b, *f, Y, -1] += 1
    actual = {w: h - s for w, (_, _, _, h, s, _) in H.items() if h != s}
    assert actual == dict(expected) and sum(actual.values()) == 441
    print(len(H), "native blocks", len(actual), "with excess", sum(actual.values()))


def check_compact():
    table = json.loads((here / "census.json").read_text())
    assert len(table["counts"]) == 30
    for row in table["counts"]:
        n, spin2, s, y = row[:4]
        assert y == n + 8 - s - spin2 and n in (4, 7)
        t = (s, s, n - s, 4 - s, 4 - s)
        a = compact(t, y)
        b = prim(t, y) if t[4] >= 2 else (0, 0)
        assert row[4:] == a + list(b), (row, a, b)
        assert a[0] == sum(a[1:4])
    print("native compact and primary counts", len(table["counts"]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check_excess()
    check_compact()
