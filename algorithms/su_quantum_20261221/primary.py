"""Signed primary diagrams, possible input relations and the final native counts."""

from collections import Counter
from pathlib import Path
from functools import cache
import gzip, json, csv
import sys

if not __debug__:
    raise RuntimeError("enable assertions")
ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent / "su3_window_20261221/level36/data"


def code(t):
    return "".join(chr(x + 64) for x in t)


def shape(s):
    return tuple(ord(x) - 64 for x in s)


def degree(s):
    return sum(shape(s))


def inside(s, t):
    return len(s) <= len(t) and all(i <= j for i, j in zip(s, t))


def horizontal(s, t):
    return (
        inside(s, t) and len(s) >= len(t) - 1 and all(i >= j for i, j in zip(s, t[1:]))
    )


def vertical(s, t):
    return inside(s, t) and all(i - j <= 1 for i, j in zip(t, s + (0,) * len(t)))


def level(t):
    return 2 * sum(t) + sum(t[3:])


with gzip.open(BASE / "su3-36.json.gz", "rt") as f:
    rows = {code(v["t"]): v for v in json.load(f)}
with gzip.open(BASE / "su3-36-cartan.jsonl.gz", "rt") as f:
    cartan = {(code(q["t"]), q["Y"]): q["cartan"] for q in map(json.loads, f)}


def candidates(verbose=False):
    seeds = Counter()
    targets = set()
    for s, v in sorted(rows.items(), key=lambda p: (level(shape(p[0])), p[0])):
        t = shape(s)
        for y, (h, k) in enumerate(zip(v["H"], v["stable"])):
            h -= int((s, y) == ("FFF", 11))
            # At EEEB the hit removes a stable vector, leaving the same difference.
            for sign in (1, -1):
                m = v["opposite"][y] if sign != (-1) ** y else h - k - v["opposite"][y]
                m -= sum(
                    a
                    for (u, b, c), a in seeds.items()
                    if y == b and sign == c and vertical(u, t)
                )
                if not m:
                    continue
                assert m == 1
                seeds[t, y, sign] = m
                prev = []
                for order in range(1, t[3:].count(2) + 1):
                    u = tuple(a + order for a in t[:3]) + t[3 + order :]
                    if (-1) ** (y + order) != sign:
                        continue
                    assert code(u) in rows and level(u) == level(t)
                    prev.append((code(u), y + order))
                if verbose:
                    print(level(t), s, y, sign, prev)
                targets.update(prev)
    assert len(seeds) == 26 and len(targets) == 14
    # A leading component in the hit at (EEEB,11,-) has this same spin
    # on division. There is no negative lowest component there.
    assert not any(
        level(t) == 36
        and t[0] == t[2]
        and 1 not in t[3:]
        and sum(t) - y == 6
        and sign == -1
        for t, y, sign in seeds
    )
    return targets


@cache
def parents(t, y):
    a = []
    for s, w in sorted(rows.items()):
        k = degree(t) - degree(s)
        if k not in (1, 2, 3) or not horizontal(s, t):
            continue
        i = y - (k if k > 1 else 0)
        if 2 <= i <= degree(s) and w["stable"][i]:
            a.append((s, i, w["stable"][i]))
    return a


def scope():
    nodes = set()

    def walk(t, y):
        if (t, y) in nodes:
            return
        nodes.add((t, y))
        for s, i, _ in parents(t, y):
            walk(s, i)

    for s, y in candidates():
        walk(s, y)
    assert len(nodes) == 750
    return nodes


def totals():
    bylevel = Counter()
    full = Counter()
    hit = (36, 0, 0, 6, 6, 6, 11, -1)
    loss = (36, 1, 1, 5, 5, 5, 11, -1)
    gain = (36, 4, 4, 2, 2, 2, 9, 1)
    marks = Counter()
    terms = []
    with (
        gzip.open(BASE / "su3-36.csv.gz", "rt") as f,
        gzip.open(BASE / "fates.csv.gz", "rt") as g,
    ):
        for u, v in zip(csv.DictReader(f), csv.DictReader(g), strict=True):
            a, b = (
                tuple(map(int, list(u.values())[:8])),
                tuple(map(int, list(v.values())[:8])),
            )
            assert a == b
            h, s = int(u["classical"]), int(u["stable"])
            f = int(v["surviving"])
            assert f == h - int(a in (hit, loss))
            k = s - int(a == loss) + int(a == gain)
            if a in (hit, loss, gain):
                marks[a] += 1
            assert 0 <= k <= f
            bylevel[a[0]] += f - k
            full.update(
                dict(classical=h, stable=s, survive=f, protected=k, quotient=f - k)
            )
            if f > k:
                terms.append([*a, f, k, f - k])
    assert marks == Counter((hit, loss, gain))
    assert full == dict(
        classical=248278033,
        stable=248264292,
        survive=248278031,
        protected=248264292,
        quotient=13739,
    )
    print("levels", [(j, v) for j, v in sorted(bylevel.items()) if v])
    print("all", dict(full), "rows in quotient", len(terms))
    return terms


def table(record):
    import io, hashlib

    f = io.StringIO()
    w = csv.writer(f, lineterminator="\n")
    w.writerow(
        [
            "j",
            "n_plus",
            "n_minus",
            "theta_1",
            "theta_2",
            "theta_3",
            "length",
            "conjugation",
            "surviving",
            "protected",
            "quantum_fortuitous",
        ]
    )
    w.writerows(totals())
    b = f.getvalue().encode()
    file = ROOT / "su3-quotient.csv.gz"
    if record:
        file.write_bytes(gzip.compress(b, mtime=0))
    assert gzip.decompress(file.read_bytes()) == b
    print(file.name, "uncompressed", hashlib.sha256(b).hexdigest())


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--record"])
    candidates(True)
    table(bool(sys.argv[1:]))
