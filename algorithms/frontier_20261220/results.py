"""Reconstruct Taylor ranks, check all signed dimensions and certify the exceptions."""

from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path

from manifest import DATA, ROOT, save

G_EXTRA = {(5, 2, 2, 2), (4, 3, 2, 2)}


def rows(file):
    if isinstance(file, Path):
        return [json.loads(line) for line in file.read_bytes().splitlines()]
    return file


def diagrams(file, group, cap, fold, secondary):
    by = defaultdict(dict)
    for r in rows(file):
        t = tuple(r["t"])
        e = r["sign"]
        assert e == 1 or (fold and e == -1)
        y = r["Y"]
        assert 0 <= y <= sum(t) and (e, y) not in by[t]
        assert (len(t) <= 3 or t[3] <= 2) and 2 * sum(t) + sum(t[3:]) <= cap
        by[t][e, y] = r
    out = {}
    for t, entries in by.items():
        d = sum(t)
        signs = (1, -1) if fold else (1,)
        assert len(entries) == (d + 1) * len(signs)
        entry = dict(t=list(t), C=[], H=[], stable=[], products=[], ranks=[], routes={})
        if fold:
            entry.update(opposite=[], rank_by_sign=[], proper_by_sign=[])
        for y in range(d + 1):
            c = []
            h = []
            rk = []
            s = []
            g = []
            for e in signs:
                r = entries[e, y]
                c.append(r["C"])
                h.append(r["H"])
                rk.append(r["rank"])
                s.append(r["stable"])
                g.append(r["generated"])
                assert min(h[-1], rk[-1], s[-1], g[-1]) >= 0
                assert h[-1] == c[-1] - rk[-1] - (entries[e, y - 1]["rank"] if y else 0)
                assert rk[-1] == 0 or y < d
                assert s[-1] <= g[-1] <= h[-1] or not d
                if y and h[-1]:
                    route = {
                        k: v
                        for k, v in r.items()
                        if k in ("parents", "basic", "complement", "dual")
                    }
                    if "basic" in route:
                        assert route["basic"] == h[-1] == s[-1] and y == d
                        if group == "G2":
                            assert t == (y,) and y in (2, 6)
                    else:
                        cnt = 0
                        for a, b, m, n, k, cols in route["parents"]:
                            a = tuple(a)
                            assert (
                                a in out
                                and d == sum(a) + n
                                and y == m + (n if n > 1 else 0)
                            )
                            assert len(a) <= len(t) and all(
                                u <= v for u, v in zip(a, t)
                            )
                            assert all(u >= v for u, v in zip(a + (0,) * len(t), t[1:]))
                            assert n in ((1, 2, 6) if group == "G2" else (1, 2, 3))
                            assert 0 <= k < (2 if n == 6 else 1)
                            assert len(cols) and len(set(cols)) == len(cols)
                            assert 0 <= min(cols) <= max(cols) < out[a]["H"][m]
                            assert b in (0, 1) and (-1) ** b == e * (-1) ** (
                                fold * n * (n != 1)
                            )
                            cnt += len(cols)
                        assert cnt == g[-1]
                    if not secondary and g[-1] < h[-1]:
                        for a in ("complement", "dual"):
                            assert sum(len(v) for w, v in route[a]) == c[-1] * (
                                h[-1] - g[-1]
                            )
                            assert all(-125 <= x <= 125 for w, v in route[a] for x in v)
                    entry["routes"][f"{e},{y}"] = route
            entry["C"].append(c if fold else sum(c))
            entry["H"].append(sum(h))
            entry["ranks"].append(sum(rk))
            entry["stable"].append(sum(s))
            basic = (2, 6) if group == "G2" else (2, 3)
            if y in basic and t == (y,) + (1,) * (d - y):
                assert s[y % 2 if fold else 0] >= 1
                g[y % 2 if fold else 0] -= 1
            assert min(g) >= 0
            entry["products"].append(sum(g))
            if fold:
                assert s[1 - y % 2] == 0
                entry["opposite"].append(h[1 - y % 2])
                entry["rank_by_sign"].append(rk)
                entry["proper_by_sign"].append(g)
        if group == "G2":
            assert all(
                h - s == int(y == 9 and t in G_EXTRA)
                for y, (h, s) in enumerate(
                    zip(entry["H"], entry["stable"], strict=True)
                )
            )
            if t in G_EXTRA:
                assert entry["H"][7] == 0 and entry["H"][10] == 0
                assert entry["stable"][8] == entry["H"][8]
            assert all(not y % 2 or not s for y, s in enumerate(entry["stable"]))
        out[t] = entry
    return out


def pack(d):
    return [
        {k: v for k, v in row.items() if k in ("t", "H", "stable", "ranks", "C")}
        for row in d.values()
    ]


def compare(a, b, group, record, cap):
    if group == "G2":
        assert a.keys() == b.keys() and G_EXTRA <= a.keys()
        previous = DATA / "g2-23.json.gz"
    else:
        previous = ROOT.parent / "su_windows_20261220/data/su3.json.gz"
    for t, v in b.items():
        r = a[t]
        assert all(v[k] == r[k] for k in ("H", "stable", "ranks")), (
            t,
            v["H"],
            r["H"],
            v["stable"],
            r["stable"],
        )
        assert v["C"] == (r["C"] if group == "G2" else list(map(sum, r["C"])))
    print(
        "Second prime",
        len(b),
        "full diagrams,",
        sum(len(r["H"]) for r in b.values()),
        "lengths passed",
    )
    prev = json.loads(gzip.decompress(previous.read_bytes()))
    for v in prev:
        r = a[tuple(v["t"])]
        assert all(v[k] == r[k] for k in ("C", "H", "stable", "products", "ranks"))
    print(
        "Matched all older",
        len(prev),
        "diagrams",
        sum(len(v["H"]) for v in prev),
        "lengths",
    )
    raw = (json.dumps(pack(b), separators=(",", ":"), sort_keys=True) + "\n").encode()
    path = DATA / f"{group.lower()}-{cap}-239.json"
    if record:
        path.write_bytes(raw)
    assert path.read_bytes() == raw
    print(path.name, hashlib.sha256(raw).hexdigest())


def generate(group, cap, primary, alternate, record):
    a = diagrams(primary, group, cap, group == "SU3", False)
    b = diagrams(alternate, group, cap, False, True)
    compare(a, b, group, record, cap)
    if group == "G2":
        save(group, cap, list(a.values()), record)
    else:
        from unitary import write

        write(group, cap, list(a.values()), record)
