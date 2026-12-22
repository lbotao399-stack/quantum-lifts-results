"""Independent lower bounds from the two first lines at letter number twelve."""

import csv
import sys
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parent
EARLY = ROOT.parent / "so9_sp4_window_20261221"
LATE = ROOT.parent / "so9_sp4_33_20261221"
sys.path.insert(0, str(EARLY))
import products as p

if not __debug__:
    raise RuntimeError("enable assertions")


def label(t):
    return "".join(chr(x + 64) for x in t)


def parents(t):
    for i in range(len(t)):
        for j in range(i + 1, len(t)):
            w = tuple(x - (k in (i, j)) for k, x in enumerate(t))
            if sorted(w, reverse=True) != list(w):
                continue
            for _, u in p.grow(tuple(x for x in w if x)):
                if len(u) >= 4 and u[3] == 2:
                    yield u


def allowed():
    seq = {16: {p.shp("FECB")}}
    for d in range(15, 11, -1):
        seq[d] = {s for t in seq[d + 1] for s in parents(t)}
        if d == 15:
            seq[d].add(p.shp("EDBBB"))
    return seq


def step(block, targets):
    out = defaultdict(list)
    for t, vs in sorted(block.items()):
        for i, w in p.grow(t):
            for j, u in p.grow(w):
                if i == j:
                    continue
                branch = {
                    h: tuple(x - (k == h) for k, x in enumerate(u) if x - (k == h))
                    for h in range(len(u))
                }
                branch = {h: b for h, b in branch.items() if b in targets}
                if not branch:
                    continue
                for x in vs:
                    extra = {(a, b + (i, j), g): v for (a, b, g), v in x.items()}
                    z = p.inc(
                        extra.copy(), p.swap(extra, len(next(iter(extra))[1]) - 2), -1
                    )
                    if not z:
                        continue
                    z = p.lower(z)
                    for h, b in branch.items():
                        v = {
                            (a, r[:-1], g): q
                            for (a, r, g), q in z.items()
                            if r[-1] == h
                        }
                        if v:
                            out[b].append(v)
    return {t: p.comp(v) for t, v in out.items()}


def lower_bounds(dual, old):
    p.dual = dual
    a, b = map(p.shp, ["DBBB", "BBBBB"])
    seq = allowed()
    X = {
        p.shp(t): p.pairseed(v, p.shp(t))
        for t, v in [
            ("FBBB", {a: 1}),
            ("EBBBA", {a: 1}),
            ("DBBBB", {a: 1, b: -3 if dual else 1}),
            ("BBBBBB", {b: 1}),
        ]
    }
    result = {}
    for d in range(12, 17):
        if d > 12:
            X = step(X, seq[d])
        if d == 13:
            for t in map(p.shp, ("DDBBA", "EDBB")):
                assert not X.get(t)
                X[t] = p.fresh(t)
                assert len(X[t]) == 1
        for t, vs in X.items():
            assert sum(t) == d
            if p.J(t) <= 33:
                assert len(vs) <= old[t], (t, len(vs), old[t])
            for v in vs:
                assert p.swap(v, 0) == v
                assert all(0 <= g <= d - 12 for a, r, g in v)
                for h in range(d - 11):
                    part = p.prefix(v, h)
                    for i in range(2, d - 11):
                        if part and i != h + 1:
                            assert not p.inc(part.copy(), p.swap(part, i))
            result[t] = len(vs)
        print("dual", int(dual), d, sorted((label(t), len(v)) for t, v in X.items()))
    return result


def vertical(s, t):
    return len(s) <= len(t) and all(
        x - y in (0, 1) for x, y in zip(t, s + (0,) * len(t))
    )


def compare():
    path = LATE / "data/first.csv"
    for f in (Path(__file__), EARLY / "products.py", path):
        print(f.name, sha256(f.read_bytes()).hexdigest())
    old = Counter()
    for r in csv.DictReader(path.open()):
        if int(r["length"]) == 12:
            t = p.shp(r["target"])
            assert not old[t]
            old[t] = int(r["rank"])
    first = lower_bounds(False, old)
    assert lower_bounds(True, old) == first
    initial = {}
    for t in sorted(old, key=lambda s: (sum(s), s)):
        a = old[t] - sum(n for s, n in initial.items() if vertical(s, t))
        if a:
            initial[t] = a
    for t, n in [(p.shp("FECB"), 2), (p.shp("EDBBB"), 7)]:
        contrib = {label(s): v for s, v in initial.items() if vertical(s, t)}
        assert first[t] == n == sum(contrib.values())
        print(
            "length 12",
            label(t),
            "rational lower bound",
            n,
            "strip comparison",
            sorted(contrib.items()),
        )


if __name__ == "__main__":
    compare()
