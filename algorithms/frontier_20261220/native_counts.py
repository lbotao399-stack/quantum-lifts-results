"""Independent native-weight G2 check using the Weyl denominator in root coordinates."""

from collections import Counter, defaultdict
import csv
from functools import cache
import gzip
import hashlib
from itertools import combinations, product
import json
from math import factorial, prod
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
sys.path.insert(0, str(ROOT.parent / "su_windows_20261220"))
from review import decompose, decompositions  # noqa: E402

ROOTS = ((1, 0), (0, 1), (1, 1), (2, 1), (3, 1), (3, 2))


@cache
def root_power(c):
    if not c:
        return {(0, 0): 1}
    a = Counter()
    for (u, v), m in root_power(c[:-1]).items():
        a[u, v] += 2 * m
        for r, s in ROOTS:
            a[u + c[-1] * r, v + c[-1] * s] += m
            a[u - c[-1] * r, v - c[-1] * s] += m
    return a


def colour(c):
    w = root_power(c)
    return sum(
        (-1) ** k * w.get((sum(r for r, s in a), sum(s for r, s in a)), 0)
        for k in range(7)
        for a in combinations(ROOTS, k)
    )


@cache
def cycles(y):
    out = Counter()
    for c in decompositions(y):
        order = prod(k**i * factorial(i) for k, i in Counter(c).items())
        f = (-1) ** (y - len(c)) * colour(c) * factorial(y) // order
        for bits in product([False, True], repeat=len(c)):
            u = tuple(k for k, b in zip(c, bits) if b)
            out[u] += (-1) ** (len(c) - len(u)) * f
    return {c: w for c, w in out.items() if w}


@cache
def terms(c):
    a, b = [1] + [0] * 32, [1] + [0] * 32
    for k in c:
        for x in range(k, len(a)):
            a[x] += a[x - k]
        for x in range(len(b) - 1, k - 1, -1):
            b[x] += (-1) ** (k - 1) * b[x - k]
    return a, b


@cache
def cochain(y, q):
    r, s, i, j, k = q
    v = sum(
        w * a[r] * a[s] * b[i] * b[j] * b[k]
        for c, w in cycles(y).items()
        for a, b in [terms(c)]
    )
    assert v >= 0 and not v % factorial(y)
    return v // factorial(y)


def verify(cap):
    stem = "g2-" + str(cap)
    a = gzip.decompress((DATA / (stem + ".json.gz")).read_bytes())
    b = gzip.decompress((DATA / (stem + ".csv.gz")).read_bytes())
    summary = json.loads((DATA / (stem + "-summary.json")).read_bytes())
    print(
        "diagrams",
        hashlib.sha256(a).hexdigest(),
        "native",
        hashlib.sha256(b).hexdigest(),
    )
    all_t = {
        t
        for n in range(cap // 2 + 1)
        for t in decompositions(n)
        if (len(t) < 4 or t[3] <= 2) and 2 * n + sum(t[3:]) <= cap
    }
    projections = defaultdict(Counter)
    for item in json.loads(a):
        t = tuple(item["t"])
        all_t.remove(t)
        weights = decompose(t, cap)
        assert weights
        assert len(item["H"]) == sum(t) + 1 and item["ranks"][-1] == 0
        for y, (n, r, h, v, p) in enumerate(
            zip(
                item["C"],
                item["ranks"],
                item["H"],
                item["stable"],
                item["products"],
                strict=True,
            )
        ):
            assert r >= 0 and h == v and h == n - item["ranks"][y - 1] - r
            assert p == v - int(
                not t or y in (2, 6) and t == (y,) + (1,) * (sum(t) - y)
            )
            if cap == 23:
                assert not y % 2 or not h
            if n:
                for q, m in weights.items():
                    projections[q, y].update(finite=n * m, h=h * m, p=p * m)
    assert not all_t
    expected = set()
    for u in range(cap // 3 + 1):
        for v in range((cap - 3 * u) // 3 + 1):
            left = (cap - 3 * (u + v)) // 2
            for i in range(left + 1):
                for j in range(left - i + 1):
                    for k in range(left - i - j + 1):
                        q = (u, v, i, j, k)
                        for y in range(sum(q) + 1):
                            expected.add((q, y))
    count = 0
    native = csv.reader(b.decode().splitlines())
    fields = next(native)
    totals = defaultdict(Counter)
    positive = Counter()
    for raw in native:
        (l, u, v, i, j, k, y, e, n, r, s, h, stable, p, t, ts, tp, ex, un, m, z) = map(
            int, raw
        )
        q = u, v, i, j, k
        expected.remove((q, y))
        assert e == 1 and l == 2 * sum(q) + u + v
        assert n == cochain(y, tuple(sorted(q[:2]) + sorted(q[2:])))
        obj = projections[q, y]
        assert [n, h, p] == [obj["finite"], obj["h"], obj["p"]]
        assert h == stable == n - r - s and h >= p >= 0 and min(r, s) >= 0
        if y == 0:
            prev = 0
        assert prev == r
        prev = s
        if y == sum(q):
            assert s == 0
        for key, val in [("h", t), ("p", tp)]:
            actual = 0
            for x, w in [(1, 0), (0, 1), (1, 1)]:
                a = (u - x, v - w, i, j, k)
                if any(a) and min(a) >= 0:
                    actual += (-1) ** (x * w) * projections[a, y][key]
            assert actual == val
        assert ts == t and ex == z == 0 and un == h - p and m == h - p - t + tp >= 0
        totals[l].update(dict(zip(fields[8:], map(int, raw[8:]), strict=True)))
        totals[l].update(
            blocks=1, nonzero_cochain_blocks=int(n > 0), nonzero_blocks=int(h > 0)
        )
        positive[q] += h
        count += 1
    assert not expected
    for q, v in positive.items():
        totals[2 * sum(q) + sum(q[:2])].update(charges=1, nonzero_charges=int(v > 0))
    assert all(totals[l] == Counter(t) for l, t in enumerate(summary["levels"]))
    assert sum(totals.values(), Counter()) == Counter(summary["totals"])
    print(
        "G2 through",
        cap,
        len(positive),
        "charges",
        count,
        "native blocks",
        sum(positive.values()),
        "classes",
    )
    print("ROOT DENOMINATOR, TAYLOR MULTIPLICITIES AND TRANSLATIONS PASSED")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    verify(int(sys.argv[1]))
