"""Stdlib check of all reported rows, diagram dimensions and odd weights.

This reads published data only. Use run.py for the matrix calculations.
"""

from collections import Counter, defaultdict
import csv
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
from itertools import product

DATA = Path(__file__).resolve().with_name("data")
DEFECTS = ((5, 4, 2, 2, 2), (6, 4, 2, 2, 2), (5, 5, 2, 2, 2), (5, 4, 3, 2, 2))


@cache
def weights(t, count=5):
    """Remove the last letter from a semistandard hook tableau."""
    if count == 0:
        return {(): 1} if not t else {}
    lower = t[1:] + (0,) if count <= 3 else tuple(n - 1 for n in t)
    out = Counter()
    for s in product(*(range(v, n + 1) for n, v in zip(t, lower))):
        if any(i < j for i, j in zip(s, s[1:])):
            continue
        for q, m in weights(tuple(n for n in s if n), count - 1).items():
            out[q + (sum(t) - sum(s),)] += m
    return out


def diagrams(table):
    seen = set()
    ranks = Counter()
    odd = Counter()
    for row in table:
        t = tuple(row["t"])
        d = sum(t)
        assert t not in seen and d <= 16 and max(t[3:] or (0,)) <= 2
        assert 2 * d + sum(t[3:]) <= 36
        seen.add(t)
        x = row["checks"]
        exceptional = int(t in DEFECTS)
        assert x.get("restriction_codimension", 0) == exceptional
        for n, r, h in [
            ("cover", "cover_out", "stable"),
            ("finite", "Q0_out", "H"),
            ("relations", "ideal_out", "ideal_H"),
        ]:
            assert len(row[h]) == len(row[n]) == len(row[r]) == d + 1 and not row[r][-1]
            assert all(
                row[n][i] == row[r][i - 1] + row[r][i] + row[h][i] for i in range(d + 1)
            )
        for y in range(d + 1):
            assert row["cover"][y] == row["finite"][y] + row["relations"][y]
            if y % 2:
                assert row["H"][y] == int(exceptional and y == 13)
                assert not row["stable"][y] and not row["products"][y]
            else:
                rank = row["ideal_H"][y] - int(exceptional and y == 14)
                assert row["stable_image"][y] == row["stable"][y] - rank
                assert row["H"][y] == row["stable_image"][y] + (
                    row["ideal_H"][y + 1] if y < d else 0
                )
            assert row["ideal_H"][y] == sum(
                r for p, q, r in x.get("graded", ()) if d - p - q == y
            )
        if exceptional:
            for (i, k, l, m, n), r in weights(t).items():
                j = 2 * d + m + n
                if j <= 36:
                    odd[j, m, n, i, k, l, 13, 1] += r
        for p, (_, _, h) in enumerate(x.get("open", ())):
            ranks["base"] += h
        ranks["jumps"] += sum(r for _, r in x.get("jump", ()))
        ranks["ideal"] += sum(row["ideal_H"])
        ranks["marks"] += x.get("mark_rank", 0)
        ranks["hook"] += x.get("mixed_rank", 0)
        ranks["one_pair"] += "rational_one_leg" in x
    assert len(seen) == 755 and ranks == dict(
        base=5719, jumps=50, ideal=14027, marks=1246, hook=325, one_pair=55
    )
    print("Taylor diagrams", len(seen), dict(ranks))
    return odd


def audit():
    summary = json.loads((DATA / "summary.json").read_bytes())
    for key, name in [
        ("native", "so9.csv.gz"),
        ("diagrams", "so9.json.gz"),
        ("levels", "levels.csv"),
    ]:
        path = DATA / name
        with gzip.open(path, "rb") if name.endswith("gz") else open(path, "rb") as f:
            digest = sha256()
            for b in iter(lambda: f.read(65536), b""):
                digest.update(b)
        assert digest.hexdigest() == summary[key + "_sha256"]
    with gzip.open(DATA / "so9.json.gz") as f:
        odd = diagrams(json.load(f))
    expected = Counter()
    for (level, *_), n in odd.items():
        expected[level] += n
    assert expected == {34: 15, 35: 90, 36: 270}
    totals = defaultdict(Counter)
    omitted = Counter()
    with (
        gzip.open(DATA / "so9.csv.gz", "rt") as f,
        gzip.open(
            DATA.parent.parent / "so11_window_20261220" / "scope.csv.gz", "rt"
        ) as u,
    ):
        src = csv.reader(u)
        dst = csv.reader(f)
        fields = next(dst)
        assert fields[:8] == next(src)
        for ref in src:
            j, m, n, i, k, l, y, r = map(int, ref)
            assert r == 1 and j == 3 * (m + n) + 2 * (i + k + l)
            if m + n + i + k + l > 16:
                omitted[j] += 1
                continue
            row = next(dst)
            assert row[:8] == ref
            if not y:
                ranks = [0] * 3
                is_nonzero = False
            z = dict(zip(fields[8:], map(int, row[8:]), strict=True))
            assert min(z.values()) >= 0 and z["Q0_in"] == ranks[0]
            for h, (c, out, b) in enumerate(
                [
                    ("finite_cochains", "Q0_out", "classical"),
                    ("finite_identities", "ideal_Q0_out", "ideal_H"),
                    ("stable_cochains", "stable_Q0_out", "stable_H"),
                ]
            ):
                assert z[c] == z[out] + z[b] + ranks[h]
                ranks[h] = z[out]
            if y == m + n + i + k + l:
                assert not any(ranks)
            a, b, c, h = [
                z[p]
                for p in (
                    "stable_image",
                    "proper_products",
                    "stable_products",
                    "classical",
                )
            ]
            assert z["stable_cochains"] == z["finite_cochains"] + z["finite_identities"]
            assert z["outside_stable_and_products"] == h - a - b + c
            assert z["outside_products"] == h - b and z["outside_stable"] == h - a
            if y % 2:
                assert odd.pop((j, m, n, i, k, l, y, r), 0) == h
            z.update(
                blocks=1,
                charges=int(not y),
                empty_cochains=int(z["finite_cochains"] == 0),
                nonzero=int(h > 0),
                support=int(h > 0 and not is_nonzero),
                odd_length=(y % 2) * h,
            )
            is_nonzero = is_nonzero or h > 0
            totals[j].update(z)
        assert next(dst, None) is None and not odd
    with (DATA / "levels.csv").open() as f:
        for row in csv.DictReader(f):
            j = int(row.pop("level"))
            assert int(row.pop("omitted")) == omitted[j]
            assert totals[j] == {k: int(v) for k, v in row.items()}
    for key, limit in [("complete", 33), ("all_reported", 36)]:
        z = Counter()
        for j in range(limit + 1):
            z.update(totals[j])
        assert dict(z) == summary[key]
        print(key, z["blocks"], z["nonzero"], z["classical"])
    assert omitted == {34: 3078, 35: 5508, 36: 10954}
    print("odd", dict(expected), "omitted", dict(omitted))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    audit()
