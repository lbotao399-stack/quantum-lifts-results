"""Recover both incidence ranks and both classical quotients from the bounds."""

from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip, json, os, sys, subprocess
from replay import HERE, PAIR, OTHER, ALG, code, shape, stage, level
from limits import vertical

DATA = HERE / "data"


def diagram(path):
    return {tuple(x["t"]): x for x in json.load(gzip.open(path))}


def basis(ledger, y):
    lowest = Counter()
    for t in sorted({s for s, k in ledger if k == y}, key=sum):
        n = ledger[t, y] - sum(m for u, m in lowest.items() if vertical(u, t))
        assert n >= 0, (code(t), y, n)
        if n:
            lowest[t] = n
    return lowest


def endpoints(p, old, region):
    from spin import allr, e, lr

    rows = defaultdict(dict)
    report = DATA / ("endpoint-" + str(p) + ".txt")
    for line in report.read_text().splitlines():
        a, s, *vals = line.split()
        t = shape(s)
        if a == "part":
            assert vals[1] == "q1"
            del vals[1]
        if a == "raw":
            assert (
                len(vals) == 9
                and vals[:6:2] == ["columns", "closed", "open"]
                and vals[6:8] == ["row", "upper"]
            )
            vals = [vals[i] for i in (1, 3, 5, 8)]
        v = tuple(map(int, vals))
        if a in ("part", "op", "omit", "primitive"):
            k = (t, v[0])
            v = v[1:]
        else:
            k = t
        assert t in region and k not in rows[a]
        rows[a][k] = v
    assert set(rows) == {
        "e2",
        "part",
        "op",
        "omit",
        "mixed",
        "primitive",
        "scalar",
        "raw",
    }
    base = {}
    pure = {}
    for t, v in rows["e2"].items():
        dim, out, h = v[::3], v[1::3], v[2::3]
        assert len(v) == 3 * (sum(t) - 7) and min(v) >= 0 and out[-1] == 0
        assert list(dim) == [e[t].get(i, 0) for i in range(len(dim))]
        assert all(d == out[i] + out[i - 1] + h[i] for i, d in enumerate(dim))
        base[t] = h
        pure[t] = list(zip(dim, out, h))
        if t in old:
            assert old[t]["checks"]["open"] == list(map(list, pure[t]))
    assert set(base) == {t for t in region if e.get(t)}
    x = allr(base)
    jump = Counter()
    for t, z in old.items():
        for i, k in z["checks"].get("jump", []):
            jump[t, i] = k
    for (t, i), (b, m, k) in rows["part"].items():
        assert (x[t][i, 0], x[t][i - 2, 1]) == (m, b) and 0 <= k <= min(m, b)
        jump[t, i] = k
    for t in region:
        for i in range(2, sum(t) - 7):
            if t not in old and x[t][i, 0] and x[t][i - 2, 1]:
                assert (t, i) in rows["part"]
            n = jump[t, i]
            if n:
                x[t][i, 0] -= n
                x[t][i - 2, 1] -= n
    ideal = Counter()
    for t in region:
        for (i, q), n in x[t].items():
            assert n >= 0
            ideal[t, sum(t) - i - q] += n
        if t in old:
            assert [ideal[t, y] for y in range(sum(t) + 1)] == old[t]["ideal_H"]

    def extensions(s):
        return int(vertical(shape(s), t))

    for t in region:
        assert ideal[t, 9] == extensions("CCC")
        if t in old:
            continue
        d = sum(t)
        assert not any(ideal[t, y] for y in range(1, d + 1, 2) if y not in (9, 11, 13))
        n = ideal[t, 11]
        if n:
            i = d - 11
            if d == 15:
                assert code(t) in ("FED", "EEE") and n == 1 and extensions("EDD")
            else:
                b, r, w = rows["mixed"][t]
                assert b == r + jump[t, i + 1] and r <= w
                assert r == x[t][i - 1, 1] + x[t][i - 2, 2]
                assert n == r + x[t][i - 3, 3] + extensions("ECCAA")
                assert x[t][i - 3, 3] == int(code(t) in ("EDCAA", "DDDB", "DDDAA"))
                assert x[t][i, 0] == extensions("ECCAA")
        n = ideal[t, 13]
        assert n == {"GDD": 2, "FED": 1, "FFC": 1}.get(code(t), 0)
        if n:
            assert x[t][0, 2] == n
            ideal[t, 13] = 0
            ideal[t, 12] -= n
        if d % 2 == 0 and x[t][0, 0]:
            y, b, r, m = rows["scalar"][t]
            assert y == d and b == r == x[t][0, 0] <= m
        for i in range(1, d - 7):
            y = d - i
            if y % 2 or not (x[t][i, 0] or x[t][i - 1, 1]):
                continue
            tag = "omit" if i == 2 and y == 12 else "op"
            m, r, b, u, c, k = rows[tag][t, i]
            assert m == x[t][i, 0] and k == jump[t, i] and 0 <= r <= m
            assert (
                b == x[t][i - 1, 1] + jump[t, i + 1]
                and c >= r + u
                and 0 <= u <= x[t][i - 1, 1]
            )
            if y == 12 and code(t) in DIRECT:
                continue
            if i == 2 and y == 12 and u < x[t][i - 1, 1]:
                cols, h, z, cap = rows["raw"][t]
                one = sum(
                    x[w][0, 0] * dict(lr(w, (y - sum(w), 1, 1))).get(t, 0)
                    for w in region
                    if sum(w) in (8, 10)
                )
                assert x[t][0, 2] == one + h and cap == b and z <= min(cols - h, cap)
                u = max(u, z)
            assert r == m and u == x[t][i - 1, 1], (code(t), y, r, m, u, x[t][i - 1, 1])
    print(
        p,
        sha256(report.read_bytes()).hexdigest(),
        len(base),
        "ordinary",
        sum(sum(a) for a in base.values()),
        "after restrictions",
        sum(ideal.values()),
    )
    return +ideal


DIRECT = set("IF GGA EEE EBBBB DCBBB HBBB EEBB GCBB FCCB FDBB EDCB GDD FED FFC".split())


def products(ideal, region):
    from spin import lr

    domain = Counter()
    for (t, y), n in ideal.items():
        if y == 9:
            for k in range(16 - sum(t) - 2):
                for u, m in lr(t, (2,) + (1,) * k):
                    domain[u] += m * n
    new = Counter()
    for t in sorted(region, key=sum):
        left = domain[t] - sum(n for v, n in new.items() if vertical(v, t))
        diff = left - ideal[t, 11]
        assert min(0, diff) == -int(vertical(shape("ECCAA"), t)), (
            code(t),
            left,
            ideal[t, 11],
        )
        if diff > 0:
            new[t] = diff
    print("quadratic relations", sorted((code(t), n) for t, n in new.items()))
    assert new == Counter(shape(s) for s in "CCCB DCCA ECC CCCBA DDCA EDC".split())


def ledger(ideal, old, spectrum):
    import native

    native.ROOT = HERE
    R = Counter({((), 0): 1})
    for a, y, m, n in map(
        str.split, (OTHER / "data/cartan.txt").read_text().splitlines()
    ):
        R[shape(a), int(y)] = int(n)
    defect = Counter()
    for t, z in old.items():
        for y, n in enumerate(z["ideal_kernel"]):
            defect[t, y] = n
    for t in spectrum:
        if t in old:
            continue
        for y in range(1, sum(t) + 1, 2):
            defect[t, y] = ideal[t, y]
        defect[t, 12] = dict(
            EBBBB=1, DCBBB=1, HBBB=1, GCBB=2, FDBB=2, FCCB=1, EDCB=1
        ).get(code(t), 0)
    three = 0
    for t in spectrum:
        if sum(t) != 9 or len(t) > 3:
            continue
        a, b, c = (t + (0, 0))[:3]
        three += (a - b + 1) * (a - c + 2) * (b - c + 1) // 2 * ideal[t, 8]
    assert three == 323
    assert [sum(n for (t, k), n in ideal.items() if k == y) for y in range(8, 16)] == [
        67,
        15,
        1602,
        59,
        4356,
        0,
        1930,
        0,
    ]
    seed = basis(defect, 12)
    assert seed == Counter(
        {shape(s): 1 for s in "GBBB FCBB ECBBA EBBBB DCBBB FDBB EDCB".split()}
    )
    data = []
    for t, z in spectrum.items():
        d = sum(t)
        if t in old:
            assert all(
                z[k] == old[t][k] for k in ("cover", "finite", "relations", "stable")
            )
            data.append(old[t])
            continue
        z["checks"] = {"endpoint": code(t)}
        z["ideal_H"] = [ideal[t, y] for y in range(d + 1)]
        z["ideal_kernel"] = [defect[t, y] for y in range(d + 1)]
        z["ideal_out"] = native.ranks(z["relations"], z["ideal_H"])
        z["cover_out"] = native.ranks(z["cover"], z["stable"])
        for k in native.KEYS[8:]:
            z[k] = []
        for y, m in enumerate(z["stable"]):
            e = defect[t, y]
            assert 0 <= e <= ideal[t, y]
            b = m - ideal[t, y] + e
            h = b + defect[t, y + 1]
            assert m >= b >= R[t, y] and (not y % 2 or m == b == 0)
            if e and y % 2 == 0:
                assert y == 12 and (b == R[t, y] or code(t) in ("EDCB", "FCCB"))
            c = b - int(y in (2, 4, 6) and t == (y,) + (1,) * (d - y))
            prod = c
            if y == 10:
                prod += h - b - int(vertical(shape("ECCAA"), t))
            q = seed[t] if y == 11 else 0
            assert 0 <= c <= b <= h and c <= prod <= h and 0 <= q <= h - b - prod + c
            for k, v in zip(native.KEYS[8:], (h, b, prod, c, q), strict=True):
                z[k].append(v)
        z["Q0_out"] = native.ranks(z["finite"], z["H"])
        data.append(z)
    assert len(data) == 424
    return sorted(data, key=lambda z: (sum(z["t"]), tuple(z["t"])))


def check(work):
    sys.path.insert(0, str(work))
    sys.path.extend(
        str(ALG / name) for name in ["su_windows_20261220", "so11_window_20261220"]
    )
    from spin import e

    spectrum = {tuple(x["t"]): x for x in json.load(open("spectrum.json"))}
    old = diagram(PAIR / "data/so7.json.gz")
    assert set(old) == {v for v in spectrum if level(v) < 30}
    A = endpoints(251, old, spectrum)
    assert A == endpoints(239, old, spectrum)
    products(A, spectrum)
    return ledger(A, old, spectrum)


def adjacent(table):
    rows = {code(tuple(r["t"])): r for r in table}
    seen = set()
    for line in (DATA / "finite.txt").read_text().splitlines():
        p, s, y, n, h, k, r = line.split()
        assert s in DIRECT and y == "11" and p in ("251", "239")
        assert (p, s) not in seen
        seen.add((p, s))
        a = rows[s]
        assert list(map(int, [n, h, k, r])) == [
            a["finite"][11],
            a["Q0_out"][10],
            a["Q0_out"][11],
            a["H"][11],
        ]
        assert int(h) + int(k) + int(r) == int(n)
        assert int(r) == a["ideal_kernel"][12]
    assert seen == {(p, s) for p in ("251", "239") for s in DIRECT}
    plane = {
        (s, int(y)): int(v)
        for s, y, n, v in map(
            str.split, (OTHER / "data/cartan.txt").read_text().splitlines()
        )
    }
    # A missing restriction and hence a finite class can also be forced
    # by a nonzero first map entirely inside the ideal. Check the adjacent
    # ranks used to lift those minors before taking any finite lower bound.
    earlier = diagram(PAIR / "data/so7.json.gz")
    odd = basis(
        Counter(
            {
                (t, 11): v["ideal_H"][11]
                for t, v in earlier.items()
                if len(v["ideal_H"]) > 11
            }
        ),
        11,
    )
    for s in ("EDCB", "FCCB", "FCCAA", "EEE", "FED"):
        n = sum(x for u, x in odd.items() if vertical(u, shape(s)))
        assert n == rows[s]["ideal_H"][11]
        print("inherited at eleven", s, n)
    lower = Counter()
    tested = set()
    for line in (DATA / "third.txt").read_text().splitlines():
        p, x, y, *w = line.split()
        j, k, h, l, n, m, r, *minor = map(int, w)
        assert p in ("239", "251") and (p, x) not in tested
        tested.add((p, x))
        a, b = rows[x], rows[y]
        assert not a["ideal_H"][13] and j + k == a["relations"][13]
        assert [j, k] == a["ideal_out"][12:14] and [h, l] == b["ideal_out"][11:13]
        assert m == b["relations"][12] - h and n <= a["relations"][12] - j
        if r:
            assert 0 < r <= min(n, m) and minor[-1] % int(p)
        lower[y] = max(lower[y], r)
    assert len(tested) == 12
    for s in sorted(DIRECT):
        a = rows[s]
        low = max(0, a["ideal_H"][12] + plane.get((s, 12), 0) - a["stable"][12])
        old = sum(vertical(shape(k), shape(s)) for k in ("GBBB", "FCBB", "ECBBA"))
        assert max(low, old, lower[s]) == a["ideal_kernel"][12], (
            s,
            low,
            old,
            a["ideal_kernel"][12],
        )
    print(
        len(seen),
        "adjacent tests",
        sha256((DATA / "finite.txt").read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError
    for program in ("quartic", "relations", "remainder"):
        flags = [] if program == "quartic" else ["--stored"]
        subprocess.run(
            [sys.executable, "-B", HERE / (program + ".py"), *flags], check=True
        )
    with TemporaryDirectory() as wd:
        d = Path(wd).resolve()
        stage(d)
        table = check(d)
        adjacent(table)
        import native

        native.ledger("so7", table, bool(sys.argv[1:]))
