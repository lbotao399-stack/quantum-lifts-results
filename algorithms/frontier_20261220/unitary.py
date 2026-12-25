"""Restore SU(3) weights, finite colour relations, products and descendants."""

import csv
import gzip
import hashlib
import io
import json
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import comb, factorial, prod

from manifest import DATA, ROOT, level, weights, charges
from native_counts import decompositions, terms


@cache
def subsets(c):
    m = Counter(c)
    return [
        (
            tuple(k for k, r in zip(m, u) for i in range(r)),
            (-1) ** (len(c) - sum(u)) * prod(comb(a, b) for a, b in zip(m.values(), u)),
        )
        for u in product(*(range(x + 1) for x in m.values()))
    ]


def order(c):
    return prod(k**v * factorial(v) for k, v in Counter(c).items())


@cache
def roots_of_square(c):
    # A cycle of length k can be unpaired exactly when k is odd.
    s = Counter(x if x % 2 else x // 2 for x in c for _ in range(1 if x % 2 else 2))
    z = 1
    for k, v in s.items():
        z *= sum(
            factorial(v) * k**i // (2**i * factorial(i) * factorial(v - 2 * i))
            for i in range(v // 2 + 1)
            if k % 2 or v == 2 * i
        )
    return z


@cache
def stable_colour(c, e):
    a = b = 0
    for s, m in subsets(c):
        a += m * order(s)
        b += m * roots_of_square(s)
    v = a + e * (-1) ** sum(c) * b
    assert not v % 2
    return v // 2


@cache
def cycle_index(y, e, fn):
    out = Counter()
    for c in decompositions(y):
        f = (-1) ** (y - len(c)) * fn(c, e) * factorial(y) // order(c)
        for s, m in subsets(c):
            out[s] += m * f
    return [(z, *terms(c)) for c, z in out.items() if z]


@cache
def dimension(y, q, e, fn):
    r, s, i, j, k = q
    v = sum(z * a[r] * a[s] * b[i] * b[j] * b[k] for z, a, b in cycle_index(y, e, fn))
    assert v >= 0 and not v % factorial(y)
    return v // factorial(y)


def expand(diagrams, cap):
    d = defaultdict(lambda: [0] * 4)
    for r in diagrams:
        t = tuple(r["t"])
        qv = [(q, f) for q, f in weights(t).items() if level(q) <= cap]
        assert qv
        for y, (n, h, s, p, k) in enumerate(
            zip(
                r["C"],
                r["H"],
                r["stable"],
                r["proper_by_sign"],
                r["opposite"],
                strict=True,
            )
        ):
            for i in (0, 1):
                x = h - k if i == y % 2 else k
                w = s if i == y % 2 else 0
                assert n[i] >= x >= w >= 0 and x >= p[i] >= 0
                if n[i]:
                    for q, z in qv:
                        a = d[q, y, (-1) ** i]
                        a[0] += n[i] * z
                        a[1] += x * z
                        a[2] += w * z
                        a[3] += p[i] * z
    return d


def write(group, cap, diagrams, record):
    assert group == "SU3"
    d = expand(diagrams, cap)
    header = [
        "j",
        "n_plus",
        "n_minus",
        "theta_1",
        "theta_2",
        "theta_3",
        "length",
        "conjugation",
        "finite_cochains",
        "incoming",
        "outgoing",
        "classical",
        "stable",
        "proper",
        "translations",
        "translation_stable",
        "translation_proper",
        "outside_stable",
        "outside_proper",
        "quotient",
        "outside_stable_and_translations",
        "stable_cochains",
        "relations",
    ]
    prior = ROOT.parent / "su_windows_20261220/data/su3.csv.gz"
    old = {}
    with gzip.open(prior, "rt") as f:
        lines = csv.reader(f)
        next(lines)
        for l in lines:
            _, j, *v = map(int, l)
            old[tuple(v[:7])] = v[7:]
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(header)
    empty = [0, 0, 0, 0]
    sums = [Counter() for i in range(cap + 1)]
    for q in charges(cap):
        j = level(q)
        total = sums[j]
        total["charges"] += 1
        canonical = tuple(sorted(q[:2]) + sorted(q[2:]))
        count = 0
        for e in (1, -1):
            incoming = 0
            for y in range(1 + sum(q)):
                key = q, y, e
                n, h, s, p = d.get(key, empty)

                def parent(x, z):
                    b = (q[0] - x, q[1] - z) + q[2:]
                    return d.get((b, y, e), empty)[1:] if any(b) else empty[1:]

                t, a, b = [
                    x + z - u
                    for x, z, u in zip(parent(1, 0), parent(0, 1), parent(1, 1))
                ]
                assert t <= h and 0 <= a <= min(s, t) and 0 <= b <= min(p, t)
                r = n - h - incoming
                assert r >= 0
                inf = dimension(y, canonical, e, stable_colour)
                rel = inf - n
                assert rel >= 0
                stat = [
                    n,
                    incoming,
                    r,
                    h,
                    s,
                    p,
                    t,
                    a,
                    b,
                    h - s,
                    h - p,
                    h - p - t + b,
                    h - s - t + a,
                    inf,
                    rel,
                ]
                assert min(stat) >= 0
                writer.writerow([j, *q, y, e, *stat])
                if j <= 30:
                    assert old.pop((*q, y, e)) == [inf, n, rel] + stat[1:12]
                total.update(dict(zip(header[8:], stat, strict=True)))
                total.update(
                    blocks=1,
                    nonzero_cochain_blocks=int(n > 0),
                    nonzero_blocks=int(h > 0),
                )
                count += h
                incoming = r
            assert incoming == 0
        total["nonzero_charges"] += int(count > 0)
    assert not old and sum(v["nonzero_cochain_blocks"] for v in sums) == len(d)
    totals = dict(sum(sums, Counter()))
    summary = dict(
        group=group,
        cap=cap,
        diagrams=len(diagrams),
        totals=totals,
        levels=list(map(dict, sums)),
    )

    def store(suffix, raw):
        file = DATA / f"su3-{cap}{suffix}"
        if record:
            file.write_bytes(
                gzip.compress(raw, mtime=0) if suffix.endswith(".gz") else raw
            )
        value = file.read_bytes()
        assert raw == (gzip.decompress(value) if suffix.endswith(".gz") else value)
        print(file.name, len(raw), hashlib.sha256(raw).hexdigest())

    store(".csv.gz", out.getvalue().encode())
    store(
        ".json.gz",
        (json.dumps(diagrams, separators=(",", ":"), sort_keys=True) + "\n").encode(),
    )
    store(
        "-summary.json", (json.dumps(summary, sort_keys=True, indent=2) + "\n").encode()
    )
    print("SU3 levels through", cap, "totals", totals)
    for j in [cap - 1, cap]:
        print("SU3 level", j, dict(sums[j]))
