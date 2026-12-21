"""Positive products in the quotient by the saturated marked span."""

from collections import Counter
from pathlib import Path
from hashlib import sha256
from itertools import zip_longest
import csv, gzip, io, json, sys

HERE = Path(__file__).resolve().parent
D = HERE / "data"
sys.path.insert(0, str(HERE.parent))
from pages import code, shape, shifted, charges, strip, vertical


def level(t):
    return 2 * sum(t) + sum(t[3:])


def weights(t):
    for q, m in strip.weights(t).items():
        if 2 * sum(t) + sum(q[3:]) <= 32:
            yield q[3:] + q[:3], m


def count(a):
    return sum(k * sum(m for q, m in weights(t)) for (t, y), k in a.items())


def main(write):
    with gzip.open(D / "sp2-32.json.gz") as f:
        data = {tuple(v["t"]): v for v in json.load(f)}
    gains = Counter()
    for row in csv.DictReader((D / "orders.csv").open()):
        if row["order"] != "1":
            continue
        s = shape(row["source"])
        k = shape(row["target"]), int(row["target_length"])
        assert shifted(s) == k[0] and k not in gains
        gains[k] = int(row["target_H"])
    assert len(gains) == 69 and count(gains) == 35673
    basic, allstates, marks, unmarked, mixed, proper = [Counter() for n in range(6)]
    for t, v in data.items():
        for y, h in enumerate(v["H"]):
            if not h:
                continue
            low = v["stable"][y]
            prod = v["products"][y]
            hit = int(y == 10 and code(t) in ("DDDB", "EDDB"))
            lost = int(y == 10 and code(t) in ("EEE", "FEE"))
            n = h - hit - lost
            a = low - hit + gains[t, y]
            single = int(not t or y in (2, 4) and t == (y,) + (1,) * (sum(t) - y))
            b = prod - low + single - (gains[t, y] if y >= 9 else 0)
            assert 0 <= b <= n - a and single <= a
            if single:
                basic[t, y] = 1
                assert level(t) < 24 or len(t[3:]) == sum(t[3:])
            if n > a:
                unmarked[t, y] = n - a
            if b:
                mixed[t, y] = b
            allstates[t, y] = n
            marks[t, y] = a
            proper[t, y] = a - single + b
            assert proper[t, y] == prod - hit + (gains[t, y] if y == 7 else 0)
    assert all(level(t) >= 24 and y in (8, 10) and len(t) >= 5 for t, y in unmarked)
    assert all(y == 8 for t, y in unmarked if level(t) <= 28)
    assert {code(t): b for (t, y), b in mixed.items()} == {
        s: 1 for s in "ECCBA ECBBB DCCBAA EDDAA DCCBB".split()
    }
    assert all(y == 10 for t, y in mixed)
    quotient = unmarked - mixed
    assert all(y == 8 or (code(t), y) == ("ECBBB", 10) for t, y in quotient)
    assert all(
        v == sum(vertical(shape(s), t) for s in ("CCCAA", "CBBBB"))
        for (t, y), v in quotient.items()
        if y == 8
    )
    assert all(level(t) > 8 or (not t or y in (2, 4)) for t, y in marks if marks[t, y])
    # A necessary condition only. The LR rule forces the mixed input
    # to contain its factor outside the marked algebra.
    cases = []
    for (t, y), h in quotient.items():
        for r in range(1, t[3:].count(2) + 1):
            u = tuple(i + r for i in t[:3]) + t[3 + r :]
            assert shifted(u, r) == t
            for s, m in unmarked:
                k = y + r - m
                if k not in (2, 4) or level(s) + 2 * k > 32 or sum(s) + k > sum(u):
                    continue
                if any(i > j for i, j in zip_longest(s, u, fillvalue=0)):
                    continue
                cases.append((code(t), y, r, code(u), code(s), m, k))
    assert sorted(cases) == [
        ("CBBBBAA", 8, 2, "EDDAA", s, 8, 2) for s in ("CCCAA", "DCCAA", "DDCAA")
    ]
    print("possible gains outside the ordinary image", sorted(cases))
    assert vertical(shape("CBBBB"), shape("CBBBBAA"))
    assert (
        quotient[shape("CBBBBAA"), 8]
        == quotient[shape("CBBBBA"), 8]
        == quotient[shape("CBBBB"), 8]
        == 1
    )
    assert not any(y == 8 for t, y in mixed)
    totals = list(
        map(count, (allstates, marks, unmarked, mixed, quotient, basic, proper))
    )
    assert totals == [25476343, 25472083, 4260, 120, 4140, 6022, 25466181]
    print(
        "survivors, marked, outside, mixed, outside all products, unit and basic, proper",
        totals,
    )
    print(
        "mixed components",
        [(code(t), count({(t, y): b})) for (t, y), b in mixed.items()],
    )
    print(
        "classical primitives turned into products",
        count({k: n for k, n in gains.items() if k[1] == 7}),
    )
    print(
        "new quotient at ECBBB",
        count({(shape("ECBBB"), 10): quotient[shape("ECBBB"), 10]}),
    )
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        "j 2E 2R1 2R2 2R3 2JL 2JR survivors marked mixed_mod_marked outside_all_products unit_or_basic proper".split()
    )
    parts = (allstates, marks, mixed, quotient, basic, proper)
    rows = [Counter() for a in parts]
    for t, y in allstates:
        for q, k in weights(t):
            c = charges(q, y)
            for a, b in zip(parts, rows, strict=True):
                b[c] += a[t, y] * k
    with gzip.open(D / "physical.csv.gz", "rt") as f:
        for row in csv.DictReader(f):
            c = tuple(map(int, list(row.values())[:7]))
            h, b, x, z, i, p = [a.pop(c, 0) for a in rows]
            assert h == int(row["survivors"]) == b + x + z == p + i + z
            assert b == int(row["Laurent_image"]) and x + z == int(row["outside"])
            if h:
                writer.writerow([*c, h, b, x, z, i, p])
    assert not any(a for a in rows if +a)
    v = out.getvalue().encode()
    path = D / "proper.csv.gz"
    if write:
        path.write_bytes(gzip.compress(v, mtime=0))
    assert gzip.decompress(path.read_bytes()) == v
    print(path.name, sha256(v).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError()
    main(bool(sys.argv[1:]))
