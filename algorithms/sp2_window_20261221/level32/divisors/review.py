"""Read the two complete projections and use an independent character determinant."""

from collections import Counter
from functools import cache
from hashlib import sha256
from math import comb
from pathlib import Path
import csv
import gzip
import json

D = Path(__file__).resolve().parent
DATA = D.parent / "data"


def rows():
    text = (D / "receipt.txt").read_text()
    assert text.count("disjoint 149 of 152 across 69 types") == 2
    assert "LATTICE PROJECTIONS THROUGH 32 PASSED" in text
    ranks = {251: {}, 239: {}}
    for line in text.splitlines():
        v = line.split()
        if len(v) == 2 and len(v[0]) == 64 and v[1].startswith("sp2_window_"):
            assert sha256((D.parents[2] / v[1]).read_bytes()).hexdigest() == v[0]
        if len(v) != 19 or v[3] != "incoming":
            continue
        assert v[3::2] == [
            "incoming", "hit", "quadratic", "both", "expected", "columns", "cpu", "memory"
        ]
        s = ranks[int(v[0])]
        key = v[1], int(v[2])
        assert key not in s
        s[key] = tuple(map(int, v[4:15:2]))
    assert len(ranks[251]) == 69 and ranks[251] == ranks[239]
    return ranks[251]


def character(t):
    # Complete characters h_n from (1+u z^3)^2/(1-u z^2)^3.
    # Expand the Jacobi-Trudi determinant by a subset recurrence.
    @cache
    def det(i, remaining):
        if not remaining:
            return {0: 1}
        v = Counter()
        for k, j in enumerate(remaining):
            n = t[i] - i + j
            if n < 0:
                continue
            for w, a in det(i + 1, remaining[:k] + remaining[k + 1 :]).items():
                for b in range(min(2, n) + 1):
                    if w + 2 * n + b <= 32:
                        v[w + 2 * n + b] += (
                            (-1) ** k * a * comb(2, b) * comb(n - b + 2, 2)
                        )
        return v

    v = det(0, tuple(range(len(t))))
    assert min(v.values()) >= 0
    return +v


def check():
    ranks = rows()
    blocks = {
        "".join(chr(x + 64) for x in row["t"]): row
        for row in json.load(gzip.open(DATA / "sp2-32.json.gz"))
    }
    moved, common, exceptions = Counter(), Counter(), []
    for v in csv.DictReader((DATA / "orders.csv").open()):
        if v["order"] != "1":
            continue
        s, y = v["source"], int(v["length"])
        r, hit, quadratic, both, n, count = ranks.pop((s, y))
        assert r == blocks[s]["ranks"][y - 1]
        assert hit == int(y == 10 and s in ("DDDB", "EDDB"))
        assert n == int(v["target_H"]) and int(v["target_leading"]) == 0
        assert both == quadratic == min(n, int(v["leading"]) - int(v["diagonal"]))
        assert count >= hit + both
        w = character(blocks[s]["t"])
        if both != n:
            exceptions.append((s, y, n, dict(w)))
        for level, mult in w.items():
            moved[level] += both * mult
            common[level] += (n - both) * mult
    assert not ranks
    assert sorted(exceptions) == [("FFD", 12, 1, {32: 6}), ("HDD", 12, 2, {32: 15})]
    print("common multiplicities", sorted(exceptions))
    dim, unit = 0, 0
    for level in csv.DictReader((DATA / "levels.csv").open()):
        j = int(level["j"])
        assert moved[j] + common[j] == int(level["simple"])
        size = int(level["Laurent_image"])
        assert size == int(level["reduced"]) + int(level["simple"])
        dim += size
        unit += size - 2 * moved[j]
        if j >= 29:
            print(j, moved[j], size - 2 * moved[j], moved[j], common[j])
    assert dim == 25472083 and unit == 25400809 and sum(moved.values()) == 35637
    print("total poles, units, zeros", sum(moved.values()), unit, sum(moved.values()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
