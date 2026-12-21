"""Verify every Sp(3) native row from signed Taylor characters using the standard library."""

from pathlib import Path
import csv, gzip, hashlib, json, sys
from collections import Counter, defaultdict

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
# Import the strip routine only. Its default cutoff and group table are unused.
import importlib.util

spec = importlib.util.spec_from_file_location(
    "strip", ROOT.parent / "so9_window_20261221/audit.py"
)
strip = importlib.util.module_from_spec(spec)
spec.loader.exec_module(strip)
weights = strip.weights


def load():
    totals = json.loads((DATA / "summary.json").read_text())
    for k, n in [
        ("native", "sp3.csv.gz"),
        ("diagrams", "sp3.json.gz"),
        ("levels", "levels.csv"),
    ]:
        b = (DATA / n).read_bytes()
        assert (
            hashlib.sha256(gzip.decompress(b) if n.endswith(".gz") else b).hexdigest()
            == totals[k + "_sha256"]
        )
    return json.load(gzip.open(DATA / "sp3.json.gz")), totals["complete"]


def verify():
    table, totals = load()
    seen = set()
    counts = Counter()
    linear = "cover finite relations cover_out ideal_out ideal_H stable Q0_out H stable_image products stable_products seeds".split()
    data = defaultdict(Counter)
    components = Counter()
    for row in table:
        t = tuple(row["t"])
        d = sum(t)
        assert t not in seen and 2 * d + sum(t[3:]) <= 27 and max(t[3:] or (0,)) <= 2
        seen.add(t)
        v = weights(t)
        for y in range(d + 1):
            for a, b, h in [
                ("cover", "cover_out", "stable"),
                ("relations", "ideal_out", "ideal_H"),
                ("finite", "Q0_out", "H"),
            ]:
                assert (
                    row[a][y] == row[b][y - 1] + row[b][y] + row[h][y]
                    and row[b][-1] == 0
                )
            assert row["cover"][y] == row["finite"][y] + row["relations"][y]
            a = row["stable_image"][y]
            odd_type = t in {
                (5, 2, 2, 2),
                (3, 2, 2, 2, 2),
                (6, 2, 2, 2),
                (5, 3, 2, 2),
                (5, 2, 2, 2, 1),
            }
            assert not (y % 2 and row["ideal_H"][y])
            assert a == row["stable"][y] - row["ideal_H"][y] + int(y == 10 and odd_type)
            outside = int(y == 9 and odd_type)
            assert row["H"][y] == a + outside
            assert (
                row["products"][y]
                == row["stable_products"][y]
                == a - int(not t or (y in (2, 4, 6) and t == (y,) + (1,) * (d - y)))
            )
            assert row["seeds"][y] == int(bool(outside) and d == 11)
            if not row["cover"][y]:
                continue
            cols = [(k, row[k][y]) for k in linear if row[k][y]]
            for w, n in v.items():
                q = w[3:] + w[:3]
                if 2 * d + sum(q[:2]) > 27:
                    continue
                for k, r in cols:
                    data[q, y][k] += n * r
                components[y] += outside * n
    assert len(seen) == 275 and +components == {9: 671}
    # The level equation is enumerated independently of the stored table.
    universe = {
        (a, b, x, y, z)
        for a in range(10)
        for b in range(10 - a)
        for x in range(14)
        for y in range(14 - x)
        for z in range(14 - x - y)
        if 3 * (a + b) + 2 * (x + y + z) <= 27
    }
    pending = {(q, l) for q in universe for l in range(sum(q) + 1)}

    def values(q, y):
        v = data.get((q, y), {})
        return [v.get(k, 0) for k in linear[8:12]]

    with gzip.open(DATA / "sp3.csv.gz", "rt") as f:
        it = csv.reader(f)
        header = next(it)
        for line in it:
            j, a, b, x, y, z, l, s, *out = map(int, line)
            q = a, b, x, y, z
            assert j == 2 * sum(q) + a + b and s == 1
            pending.remove((q, l))
            v = data.get((q, l), Counter())
            prev = data.get((q, l - 1), Counter())
            h, u, m, c = values(q, l)
            assert out[:13] == [v[k] for k in linear[:7]] + [
                prev["Q0_out"],
                v["Q0_out"],
                h,
                u,
                m,
                c,
            ]
            p = [0] * 4
            for i, k, sign in ((1, 0, 1), (0, 1, 1), (1, 1, -1)):
                w = (a - i, b - k, x, y, z)
                if min(w) >= 0 and any(w):
                    p = [b0 + sign * e for b0, e in zip(p, values(w, l), strict=True)]
            r, ru, rm, rc = p
            assert out[13:] == p + [
                h - u,
                h - m,
                h - m - r + rm,
                h - u - m + c,
                h - u - m + c - r + ru + rm - rc,
                v["seeds"],
            ]
            counts.update(dict(zip(header[8:], out, strict=True)))
            counts.update(
                dict(
                    charges=int(not l),
                    blocks=1,
                    nonzero=int(h > 0),
                    empty_cochains=int(not v["finite"]),
                    odd_length=h * (l % 2),
                    support=int(
                        not l and any(values(q, i)[0] for i in range(sum(q) + 1))
                    ),
                )
            )
    assert not pending and dict(counts) == totals
    print(
        "verified",
        len(seen),
        "shapes",
        len(universe),
        "charges",
        counts["blocks"],
        "lengths",
        counts["classical"],
        "classes",
        dict(+components),
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    verify()
