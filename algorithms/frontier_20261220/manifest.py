"""Direct enumeration of dotted-first native blocks and descendant ranks."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from pathlib import Path
import csv
import gzip
import hashlib
import io
import json

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"


def level(q):
    return 2 * sum(q) + sum(q[:2])


def charges(cap):
    for j in range(cap + 1):
        for dots in range(j % 2, j // 3 + 1, 2):
            m = (j - 3 * dots) // 2
            for a in range(dots + 1):
                for x in range(m + 1):
                    for y in range(m - x + 1):
                        yield a, dots - a, x, y, m - x - y


@cache
def weights(t, k=0):
    if k == 5:
        return {(): 1} if not t else {}
    widths = (1,) * len(t) if k < 2 else [x - y for x, y in zip(t, t[1:] + (0,))]
    out = Counter()
    for boxes in product(*(range(n + 1) for n in widths)):
        s = tuple(x - y for x, y in zip(t, boxes))
        if all(x >= y for x, y in zip(s, s[1:])):
            for lower, n in weights(tuple(i for i in s if i), k + 1).items():
                out[(sum(boxes),) + lower] += n
    return out


def expanded(group, cap, diagrams):
    assert group in ("G2", "SU3")
    d = defaultdict(lambda: [0] * 4)
    for row in diagrams:
        t = tuple(row["t"])
        states = [(q, m) for q, m in weights(t).items() if level(q) <= cap]
        assert states
        for Y, (counts, cohomology, stable, proper) in enumerate(
            zip(row["C"], row["H"], row["stable"], row["products"], strict=True)
        ):
            assert 0 <= proper <= stable <= cohomology
            if group == "G2":
                a = [[counts, cohomology, stable, proper]]
            else:
                wrong = row["opposite"][Y]
                a = [[0] * 4 for _ in range(2)]
                a[Y % 2] = [counts[Y % 2], cohomology - wrong, stable, proper]
                a[1 - Y % 2] = [counts[1 - Y % 2], wrong, 0, 0]
            for i, c in enumerate(a):
                assert c[0] >= c[1] >= c[2] >= c[3] >= 0
                if not c[0]:
                    continue
                for q, m in states:
                    v = d[q, Y, (-1) ** i]
                    for k, x in enumerate(c):
                        v[k] += x * m
    return d


def tabulate(group, cap, diagrams):
    d = expanded(group, cap, diagrams)
    names = [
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
    ]
    stream = io.StringIO()
    output = csv.writer(stream, lineterminator="\n")
    output.writerow(names)
    seen = set()
    sums = [Counter() for _ in range(cap + 1)]
    empty = (0, 0, 0, 0)
    for q in charges(cap):
        j = level(q)
        assert q not in seen
        seen.add(q)
        total = sums[j]
        total["charges"] += 1
        dimension = 0
        for sign in (1,) if group == "G2" else (-1, 1):
            r = 0
            for y in range(sum(q) + 1):
                x, h, s, p = d.get((q, y, sign), empty)
                n = x - h - r
                assert n >= 0

                def parent(i, k):
                    u = (q[0] - i, q[1] - k) + q[2:]
                    return d.get((u, y, sign), empty)[1:] if any(u) else empty[1:]

                t, a, b = [
                    m + v - w
                    for m, v, w in zip(parent(1, 0), parent(0, 1), parent(1, 1))
                ]
                assert (
                    0 <= b <= a <= t <= h
                    and a <= s
                    and b <= p
                    and t - b <= h - p
                    and t - a <= h - s
                )
                data = [
                    x,
                    r,
                    n,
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
                ]
                output.writerow([j, *q, y, sign, *data])
                total.update(dict(zip(names[8:], data, strict=True)))
                total["blocks"] += 1
                total["nonzero_cochain_blocks"] += int(x > 0)
                total["nonzero_blocks"] += int(h > 0)
                dimension += h
                r = n
            assert r == 0
        total["nonzero_charges"] += int(dimension > 0)
    assert sum(z["nonzero_cochain_blocks"] for z in sums) == len(d)
    return stream.getvalue().encode(), list(map(dict, sums))


def save(group, cap, diagrams, record):
    csvdata, levels = tabulate(group, cap, diagrams)
    stem = f"{group.lower()}-{cap}"

    def store(name, value):
        f = DATA / (stem + name)
        if record:
            DATA.mkdir(exist_ok=True)
            f.write_bytes(
                gzip.compress(value, mtime=0) if name.endswith(".gz") else value
            )
        val = f.read_bytes()
        assert value == (gzip.decompress(val) if name.endswith(".gz") else val)
        print(f.name, len(value), hashlib.sha256(value).hexdigest(), flush=True)

    store(".csv.gz", csvdata)
    store(
        ".json.gz",
        (json.dumps(diagrams, separators=(",", ":"), sort_keys=True) + "\n").encode(),
    )
    totals = dict(sum((Counter(a) for a in levels), Counter()))
    summary = dict(
        group=group, cap=cap, diagrams=len(diagrams), totals=totals, levels=levels
    )
    store(
        "-summary.json", (json.dumps(summary, indent=2, sort_keys=True) + "\n").encode()
    )
    print(group, cap, "all diagrams", len(diagrams), "totals", totals)
    for j in (cap - 1, cap):
        print(group, "level", j, levels[j])
