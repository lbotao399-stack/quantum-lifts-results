"""Compare magnetic weights, compact multiplicities, and all 49 finite projections."""

from collections import Counter, defaultdict
import csv
from functools import cache
import gzip
from itertools import permutations, combinations_with_replacement
from pathlib import Path
import sys
from trace import trace

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[1]
FINITE = HERE.parent / "finite"
sys.path.insert(0, str(FINITE))
from characters import signed, integers
from groups import GROUPS, tag, eigen


def sparse(d):
    return {k: v for k, v in d.items() if v}


@cache
def weyl(a, b, c, r):
    out = []
    for u, v, w in permutations((2, 1, 0)):
        x, y, z = a + 2 * u - 4, b + 2 * v - 2, c + 2 * w
        if x < y or y < z:
            continue
        sign = (-1) ** ((u < v) + (u < w) + (v < w))
        for h, e in ((r, 1), (r - 2, -1)):
            if h >= 0:
                out.append(((x, y, z, h), sign * e))
    return out


def compact(rows):
    ans = Counter()
    for (j, x, y, z, r, e), n in rows.items():
        for (a, b, c, t), m in weyl(x, y, z, r):
            ans[j, a, b, c, t, e] += m * n
    return sparse(ans)


def dim(a, b, c, t):
    assert a >= b >= c >= 0 and (a - b) % 2 == (b - c) % 2 == 0
    p, q = (a - b) // 2, (b - c) // 2
    return (p + 1) * (q + 1) * (p + q + 2) * (t + 1) // 2


def summarize(name, expected, h, q, finite=False):
    assert all(h.get(k, 0) >= n > 0 for k, n in q.items())
    a = Counter()
    for (*k, e), n in h.items():
        a[tuple(k)] += n * (-1) ** ((k[-1] + e) % 2)
    assert sparse(a) == expected, (
        name,
        list((sparse(a).items() ^ expected.items()))[:10],
    )
    n = sum(h.values())
    v = sum(map(abs, a.values()))
    f = sum(q.values())
    if finite:

        def spin(rows):
            return {
                (j, t, e): x - rows.get((j, t + 2, e), 0)
                for (j, t, e), x in rows.items()
                if t >= 0 and x != rows.get((j, t + 2, e), 0)
            }

        H = spin(h)
        F = spin(q)

        def d(k):
            return k[-1] + 1
    else:
        H = compact(h)
        F = compact(q)

        def d(k):
            return dim(*k[1:])

    assert min(H.values()) > 0 and all(H.get(k, 0) >= m > 0 for k, m in F.items())
    assert sum(d(k[:-1]) * m for k, m in H.items()) == n
    assert sum(d(k[:-1]) * m for k, m in F.items()) == f
    z = defaultdict(Counter)
    for (*k, e), m in H.items():
        z[tuple(k)][e] += m
    lower = pairs = 0
    for k, by in z.items():
        lower += d(k) * abs(sum((-1) ** e * m for e, m in by.items()))
        # Maximal number of disjoint adjacent pairs on a finite path.
        before = pairs
        free = 0
        for e in range(max(by) + 1):
            take = min(free, by[e])
            free = by[e] - take
            pairs += d(k) * take
        excess = (
            sum(by.values()) - abs(sum((-1) ** e * m for e, m in by.items()))
        ) // 2
        if d(k) * excess > pairs - before:
            print("nonadjacent", name, *k, ":", *(by[i] for i in range(max(by) + 1)))
    assert n >= n - 2 * pairs >= lower >= v and (n - v) % 2 == (n - lower) % 2 == 0
    print(
        name,
        len(h),
        len(a),
        len(expected),
        n,
        f,
        v,
        (n - v) // 2,
        len(H),
        len(z),
        lower,
        (n - lower) // 2,
        pairs,
        flush=True,
    )


def su(n, cap):
    table = "su3_window_20261221/level36" if n == 3 else "su4_window_20261221"
    path = ALG / table / f"data/physical-su{n}.csv.gz"
    h = {1: Counter(), -1: Counter()}
    q = {1: Counter(), -1: Counter()}
    with gzip.open(path, "rt") as f:
        data = csv.reader(f)
        next(data)
        for s in data:
            g, j, x, y, z, r, c, e, m = map(int, s[:9])
            if j <= cap:
                assert g == n and x + y + z == j
                h[c][j, x, y, z, r, e] += m
    if n == 3:
        for j, u, v, x, y, z, l, c, a, b, m in integers(
            ALG / "su_quantum_20261221/su3-quotient.csv.gz"
        ):
            assert a - b == m
            q[c][
                j,
                2 * x + u + v,
                2 * y + u + v,
                2 * z + u + v,
                u - v,
                u + v + x + y + z - l,
            ] += m
    else:
        assert cap == 28
        for i, k in combinations_with_replacement(range(3), 2):
            v = [8, 8, 8]
            v[i] += 2
            v[k] += 2
            q[-1][28, *v, 0, 3] += 1
    I, T = trace([("A", n), ("T", n)], cap)
    for c in (1, -1):
        v = {k: I.get(k, 0) + c * T.get(k, 0) for k in set(I) | set(T)}
        assert all(x % 2 == 0 for x in v.values())
        summarize(f"SU{n}_{c:+}", {k: x // 2 for k, x in v.items() if x}, h[c], q[c])
    summarize(f"SU{n}", I, h[1] + h[-1], q[1] + q[-1])


def bc(n, cap):
    I, J = trace([("B", n), ("C", n)], cap)
    assert I == J
    h = Counter()
    q = Counter()
    if n == 4:
        rows = ((k, v[10], v[13]) for k, v in signed())
    else:
        rows = (
            (s[:7], s[11], s[-1])
            for s in integers(ALG / "so7_window_20261221/level30/data/physical.csv.gz")
        )
    for (j, en, x, y, z, e, r), m, w in rows:
        assert en == j - e and j == x + y + z + 3 * e
        if m:
            h[j, x + e, y + e, z + e, r, e] += m
        if w:
            q[j, x + e, y + e, z + e, r, e] += w
    summarize(f"BC{n}", I, h, q)
    return I


def gauged(I):
    h = defaultdict(Counter)
    q = defaultdict(Counter)
    with gzip.open(FINITE / "data/charges.csv.gz", "rt") as f:
        for s in csv.DictReader(f):
            name = s["group"]
            j, e, t, m, w = (
                int(s[i]) for i in ("j", "2JL", "2JR", "survivors", "outside")
            )
            for r in range(-t, t + 1, 2):
                h[name][j, r, e] += m
                if w:
                    q[name][j, r, e] += w
    for g in GROUPS:
        ch = Counter()
        for (j, x, y, z, r), m in I.items():
            assert (x - y) % 2 == 0
            ch[j, r] += m * eigen(g, (x - y) // 2)
        assert all(v.denominator == 1 for v in ch.values())
        summarize(tag(g), sparse(ch), h[tag(g)], q[tag(g)], True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    print(
        "family rows labels support states outside abs cancellations compact_rows compact_labels compact_abs compact_cancellations adjacent"
    )
    su(3, 36)
    su(4, 28)
    bc(3, 30)
    gauged(bc(4, 34))
