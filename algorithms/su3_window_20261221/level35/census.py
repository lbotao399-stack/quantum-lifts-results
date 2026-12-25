"""Saturate both signs through 35 and compute the product and partner spaces."""

from collections import Counter, defaultdict
import csv
import gzip
import io
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import physical
import window
from window import code, shape, level, vertical, unitary
from level34.census import seeds, translated, invisible, signed_dim
from parents import CASES

if not __debug__:
    raise RuntimeError("enable assertions")
DATA = HERE / "data"


def compare(work, cap, oldfile, expected, primes=("251", "239")):
    with gzip.open(oldfile, "rt") as f:
        rows = {tuple(r["t"]): r for r in json.load(f)}
    all_shapes = {
        t
        for d in range(cap // 2 + 1)
        for t in window.decompositions(d)
        if window.decompose(t, cap)
    }
    new = all_shapes - set(rows)
    assert set(rows) < all_shapes and len(new) == expected
    assert all(level(t) == cap for t in new)
    bound = None
    for p in primes:
        d = work / p
        v = window.counts(d / "table")
        assert set(v) == all_shapes
        for t, n in v.items():
            if t in rows:
                assert n == rows[t]["C"]
            else:
                rows[t] = dict(t=list(t), C=n)
        for name in ("controls", "expanded-control"):
            ref = window.signed(d / name, rows)
            assert set(ref) == {
                (shape(s), i) for s in ("DDD", "GDD", "FDCA") for i in (0, 1)
            }
            for (t, i), r in ref.items():
                assert r == [q[i] for q in rows[t]["rank_by_sign"]]
        a = window.signed(d / "ranks", rows)
        assert set(a) == {(t, b) for t in new for b in (0, 1)}
        if bound is not None:
            assert bound == a
        bound = a
    assert bound is not None
    print("Signed length entries", *primes, sum(map(len, bound.values())))
    for t in new:
        r = rows[t]
        k = [list(x) for x in zip(bound[t, 0], bound[t, 1], strict=True)]
        r["rank_by_sign"] = k
        r["ranks"] = list(map(sum, k))
        r["opposite"], r["H"] = [], []
        for y, n in enumerate(r["C"]):
            h = [n[i] - k[y - 1][i] - k[y][i] for i in (0, 1)]
            r["opposite"].append(h[1 - y % 2])
            r["H"].append(sum(h))
    return rows, new


def exact(rows, new, c):
    locations = Counter()
    for t in sorted(new):
        r = rows[t]
        for b in (0, 1):
            slack = []
            for y in range(sum(t) + 1):
                upper = signed_dim(r, y, b)
                lower = c[t, y] + invisible(t, y) if b == y % 2 else 0
                lower += int(bool(translated(t, y)) and b == 1)
                assert 0 <= lower <= upper, (t, b, y, lower, upper)
                slack.append(upper - lower)
                if b != y % 2 and upper:
                    locations[code(t), y, (-1) ** b] = upper
                    print(
                        "opposite",
                        code(t),
                        y,
                        (-1) ** b,
                        r["C"][y][b],
                        r["rank_by_sign"][y - 1][b],
                        r["rank_by_sign"][y][b],
                        upper,
                    )
            assert not any(a and z for a, z in zip(slack, slack[1:])), (t, b, slack)
            assert sum((-1) ** y * n[b] for y, n in enumerate(r["C"])) == sum(
                (-1) ** y * signed_dim(r, y, b) for y in range(sum(t) + 1)
            )
    assert locations == {
        ("EDDBA", 10, -1): 1,
        ("HDDA", 10, -1): 1,
        ("HDDA", 11, 1): 2,
        ("HDDA", 12, -1): 1,
        ("GEDA", 10, -1): 1,
        ("GEDA", 11, 1): 2,
        ("FEEA", 11, 1): 1,
    }
    print("Opposite positions and copies", len(locations), sum(locations.values()))


def supplement(rows, work, c):
    seen = set()
    for line in (work / "supp" / "result").read_text().splitlines():
        s, *rest = line.split()
        y, n, extra, augmented = map(int, rest)
        t = shape(s)
        assert (s, y) not in seen
        seen.add((s, y))
        r = rows[t]
        rank = r["rank_by_sign"][y - 1][1]
        h = signed_dim(r, y, 1)
        assert rank + h == augmented
        assert extra == sum(len(v) for u, m, v in CASES if (s, y) == (u, m))
        if s == "HDDA":
            assert n == 0 and h == 1 and y == 12
        elif extra:
            assert (n, h) in ((13, 4), (497, 196))
            data = (work / "cart" / (s + ".relations")).read_text().splitlines()
            assert data[-2] == "bound = " + str(c[t, y])
            assert h - c[t, y] == (1 if s == "CBBBBAAA" else 2)
        else:
            assert (n, h) in ((127, 10), (614, 49))
        print("Closed columns", s, y, n, extra, "ranks", rank, augmented, "gain", h)
    assert seen == {(s, y) for s, y, _ in CASES}


def classify(rows, new, c):
    for t in sorted(new):
        r = rows[t]
        s = code(t)
        d = sum(t)
        r["stable"], r["products"], r["proper_by_sign"] = [], [], []
        for y, h in enumerate(r["H"]):
            ordinary = y % 2
            stable = c[t, y] + invisible(t, y)
            if y == 11 and s in ("FEEA", "EDDAAA"):
                stable += 2 if s == "FEEA" else 1
            more = int(y == 7 and vertical(shape("BBBBB"), t))
            if y == 9:
                more = {"CBBBBAAA": 1, "DCCBBA": 2}.get(s, 0)
            assert h - r["opposite"][y] == stable + more, (t, y, h, stable, more)
            p = [0, 0]
            p[ordinary] = stable - int(y in (2, 3) and t == (y,) + (1,) * (d - y))
            if y == 9:
                p[ordinary] += more
            if r["opposite"][y] and y >= 12:
                assert s == "HDDA" and y == 12 and r["opposite"][y] == 1
                p[1] = 1
            assert all(0 <= p[i] <= signed_dim(r, y, i) for i in (0, 1))
            r["stable"].append(stable)
            r["products"].append(sum(p))
            r["proper_by_sign"].append(p)
    for r in rows.values():
        assert not any(r["opposite"][:10])
        assert r["H"][:6] == r["stable"][:6]


def run(work, write):
    rows, new = compare(work, 35, HERE.parent / "level34/data/su3-34.json.gz", 67)
    cart = work / "cart" / "routes"
    c = window.cartan(cart, rows)
    seeds(rows, window.counts(cart.with_name("table"), True))
    exact(rows, new, c)
    supplement(rows, work, c)
    classify(rows, new, c)
    window.DATA = physical.DATA = unitary.DATA = DATA
    physical.store("su3-35-cartan.jsonl.gz", cart.read_bytes(), write)
    partners(rows, new, c, write)
    seq = [rows[t] for t in sorted(rows, key=lambda x: (sum(x), x))]
    unitary.write("SU3", 35, seq, write)
    window.audit(35)
    assert physical.matrices(3, DATA / "su3-35.csv.gz", write, rows, 35) == sum(
        sum(v["H"]) * sum(window.decompose(t, 35).values()) for t, v in rows.items()
    )


def partners(rows, new, c, write):
    def charges(t):
        tail = sum(t[3:])
        return tuple(2 * i + tail for i in (t + (0, 0, 0))[:3]) + (t[3:].count(1),)

    index = defaultdict(set)
    for u in rows:
        for m in range(sum(u) + 1):
            index[charges(u), sum(u) - m].add((u, m))
    paths = []
    positions = Counter()
    for t, v in rows.items():
        for y, h in enumerate(v["H"]):
            if h == v["stable"][y]:
                continue
            assert t[2] >= 2
            b = (y + int(bool(v["opposite"][y]))) % 2
            copies = h - v["stable"][y]
            assert signed_dim(v, y, b) == copies + (v["stable"][y] if b == y % 2 else 0)
            positions[code(t), y, b] = copies
            p = t[3:].count(2)
            matched = set()
            for r in range(-p, t[2] - 1):
                u = tuple(x - r for x in t[:3]) + (2,) * (p + r) + (1,) * t[3:].count(1)
                m = y + 1 - r
                assert 0 <= m <= sum(u) and u in rows and level(u) == level(t)
                matched.add((u, m))
                size = signed_dim(rows[u], m, b)
                lower = c[u, m] if b == m % 2 else 0
                seed = ""
                if size != lower:
                    seed = translated(t, y)
                    assert (
                        copies == 1
                        and level(t) >= 34
                        and seed
                        and level(shape(seed)) < level(t)
                    )
                paths.append(
                    [
                        level(t),
                        code(t),
                        y,
                        (-1) ** b,
                        copies,
                        r,
                        code(u),
                        m,
                        size,
                        lower,
                        seed,
                    ]
                )
            assert matched == index[charges(t), sum(t) - y - 1]
    out = io.StringIO()
    wr = csv.writer(out, lineterminator="\n")
    wr.writerow(
        [
            "j",
            "t",
            "Y",
            "C",
            "source_copies",
            "dotted_shift",
            "target_t",
            "target_Y",
            "target_dimension",
            "Cartan_rank",
            "translated_from_if_needed",
        ]
    )
    wr.writerows(sorted(paths))
    physical.store("partners.csv", out.getvalue().encode(), write)
    print(
        "Outside stable", len(positions), "positions", sum(positions.values()), "copies"
    )
    for label, test in [
        ("All physical", lambda r: True),
        ("New physical", lambda r: r[0] == 35),
        ("New formal", lambda r: r[0] == 35 and r[5] > 0),
        ("New second", lambda r: r[0] == 35 and r[5] == 2),
    ]:
        seq = list(filter(test, paths))
        print(
            label,
            len(seq),
            "shifts",
            sum(bool(v[8]) for v in seq),
            "nonempty",
            sum(bool(v[10]) for v in seq),
            "via translation",
        )


if __name__ == "__main__":
    run(Path(sys.argv[1]), "--write" in sys.argv)
