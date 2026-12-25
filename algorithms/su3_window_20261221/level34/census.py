"""Complete the signed rational ranks, two image quotients and physical tests."""

import csv
import gzip
import io
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import physical  # noqa: E402
import window  # noqa: E402
from window import code, shape, level, vertical, unitary  # noqa: E402
from parents import CASES  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")
DATA = HERE / "data"


def old():
    with gzip.open(HERE.parent / "data/su3-33.json.gz", "rt") as f:
        rows = {tuple(r["t"]): r for r in json.load(f)}
    assert len(rows) == 600
    return rows


def compare(work, cap):
    rows = old()
    v = window.counts(work / "251" / "table")
    assert v == window.counts(work / "239" / "table")
    assert set(v) == {
        t
        for d in range(cap // 2 + 1)
        for t in window.decompositions(d)
        if window.decompose(t, cap)
    }
    new = set(v) - set(rows)
    assert cap == 34 and len(new) == 92
    for t, n in v.items():
        if t in rows:
            assert n == rows[t]["C"]
        else:
            assert level(t) == cap
            rows[t] = dict(t=list(t), C=n)
    bound = []
    for p in ("251", "239"):
        d = work / p
        for name in ("controls", "expanded-control"):
            ref = window.signed(d / name, rows)
            assert set(ref) == {
                (shape(s), i) for s in ("DDD", "GDD", "FDCA") for i in (0, 1)
            }
            for (t, i), r in ref.items():
                assert r == [q[i] for q in rows[t]["rank_by_sign"]]
        a = window.signed(d / "ranks", rows)
        assert set(a) == {(t, b) for t in new for b in (0, 1)}
        bound.append(a)
    assert bound[0] == bound[1]
    print("Signed lengths at 251 and 239", sum(map(len, bound[0].values())))
    for t in new:
        r = rows[t]
        k = [list(x) for x in zip(bound[0][t, 0], bound[0][t, 1], strict=True)]
        r["rank_by_sign"] = k
        r["ranks"] = list(map(sum, k))
        r["opposite"] = []
        r["H"] = []
        for y, n in enumerate(r["C"]):
            h = [n[i] - k[y - 1][i] - k[y][i] for i in (0, 1)]
            r["opposite"].append(h[1 - y % 2])
            r["H"].append(sum(h))
    return rows, new


def previous(t):
    for j, h in enumerate(t):
        if j + 1 == len(t) or t[j + 1] != h:
            yield t[:j] + ((h - 1,) if h > 1 else ()) + t[j + 1 :]


def seeds(rows, cart_table):
    for s, y in (("DDD", 9), ("EEE", 10), ("FEE", 11)):
        u = shape(s)
        assert rows[u]["stable"][y] == rows[u]["H"][y] == 1
        assert cart_table[u][y] == [0, 0]
        assert all(rows[v]["H"][y] == 0 for v in previous(u))
    for s, y in (("BBBBB", 7), ("DCCBB", 9), ("GDD", 10), ("EDDB", 10)):
        u = shape(s)
        assert rows[u]["H"][y] == rows[u]["stable"][y] + 1
        assert rows[u]["opposite"][y] == int(y == 10)
        assert all(rows[v]["H"][y] == rows[v]["stable"][y] for v in previous(u))
    assert rows[shape("DCCBB")]["products"][9] == 50


def translated(t, y):
    if y == 7 and vertical(shape("BBBBB"), t):
        return "BBBBB"
    if y == 9 and vertical(shape("DCCBB"), t):
        return "DCCBB"
    if y == 10:
        for s in ("GDD", "EDDB"):
            if vertical(shape(s), t):
                return s
    return ""


def invisible(t, y):
    return sum(
        int(y == m and vertical(shape(s), t))
        for s, m in [("DDD", 9), ("EEE", 10), ("FEE", 11)]
    )


def signed_dim(r, y, b):
    return r["C"][y][b] - r["rank_by_sign"][y - 1][b] - r["rank_by_sign"][y][b]


def exact(rows, new, c):
    # Before knowing the rational ranks, use only cohomology lower
    # bounds from the Cartan and previously certified vertical strips.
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
            # A split can gain rank only by reducing both adjacent
            # cohomology bounds. At least one endpoint is already tight.
            assert not any(a and z for a, z in zip(slack, slack[1:])), (t, b, slack)
            assert sum((-1) ** y * n[b] for y, n in enumerate(r["C"])) == sum(
                (-1) ** y * signed_dim(r, y, b) for y in range(sum(t) + 1)
            )
    assert locations == {
        ("FDDB", 11, 1): 1,
        ("FDDB", 10, -1): 1,
        ("EEDB", 10, -1): 1,
        ("IDD", 11, 1): 1,
        ("IDD", 12, -1): 1,
        ("HED", 11, 1): 2,
        ("HED", 10, -1): 1,
        ("GEE", 10, -1): 1,
    }
    print(
        "New opposite positions and dimensions", len(locations), sum(locations.values())
    )


def supplement(rows, work, c):
    # exact() fixed the full incoming ranks. Each appended column
    # lifts from a previously verified parent. No difference of two
    # unproved rank lower bounds is used.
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
        assert extra == int(any((s, y) == (u, m) and v for u, m, v in CASES))
        if s == "IDD":
            assert n == 0 and h == 1 and y == 12
        elif extra:
            assert (n, h) in ((80, 28), (23, 7)) and h == c[t, y] + 1
            evidence = (work / "cart" / (s + ".relations")).read_text().splitlines()
            assert evidence[-2] == "bound = " + str(c[t, y])
        else:
            assert (n, h) in ((259, 17), (660, 63)) and h == c[t, y] + 1
        print("Closed columns", s, y, n, extra, "ranks", rank, augmented)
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
            if y == 11 and s in ("EEDB", "FDDAA"):
                stable += 1
            more = int(y == 9 and s in ("DBBBBAA", "CCBBBB"))
            from_seed = translated(t, y)
            more += int(from_seed in ("BBBBB", "DCCBB"))
            assert h - r["opposite"][y] == stable + more, (t, y, h, stable, more)
            p = [0, 0]
            p[ordinary] = stable - int(y in (2, 3) and t == (y,) + (1,) * (d - y))
            if y == 9:
                p[ordinary] += more
            if r["opposite"][y] and y >= 12:
                assert s == "IDD" and y == 12 and r["opposite"][y] == 1
                p[1] = 1
            assert all(0 <= p[i] <= signed_dim(r, y, i) for i in (0, 1))
            r["stable"].append(stable)
            r["products"].append(sum(p))
            r["proper_by_sign"].append(p)
    # Every proper factor at seven is stable. Each factor at ten or
    # eleven has ordinary sign. This checks all old and new diagrams.
    for r in rows.values():
        assert not any(r["opposite"][:10])
        assert r["H"][:6] == r["stable"][:6]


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
                        and t in new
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
        ("New physical", lambda r: r[0] == 34),
        ("New formal", lambda r: r[0] == 34 and r[5] > 0),
        ("New second", lambda r: r[0] == 34 and r[5] == 2),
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


def run(work, write):
    rows, new = compare(work, 34)
    cart = work / "cart" / "routes"
    c = window.cartan(cart, rows)
    seeds(rows, window.counts(cart.with_name("table"), True))
    exact(rows, new, c)
    supplement(rows, work, c)
    classify(rows, new, c)
    window.DATA = physical.DATA = unitary.DATA = DATA
    physical.store("su3-34-cartan.jsonl.gz", cart.read_bytes(), write)
    partners(rows, new, c, write)
    seq = [rows[t] for t in sorted(rows, key=lambda x: (sum(x), x))]
    unitary.write("SU3", 34, seq, write)
    window.audit(34)
    assert physical.matrices(3, DATA / "su3-34.csv.gz", write, rows, 34) == sum(
        sum(v["H"]) * sum(window.decompose(t, 34).values()) for t, v in rows.items()
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]), "--write" in sys.argv)
