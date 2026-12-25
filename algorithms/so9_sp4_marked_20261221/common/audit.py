"""Test every destination against the leading and earlier divided images."""

from collections import Counter
from pathlib import Path
from csv import DictReader
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import weights
from generate import EXPECT


def read(path):
    with path.open() as f:
        return list(DictReader(f))


def main():
    paired = weights.BASE
    marked = HERE.parent / "data"
    rows = {(v["shape"], int(v["Y"])): v for v in read(paired / "comparison.csv")}
    shifts = read(paired / "marked-shifts.csv")
    cartan = Counter()
    for v in (
        (HERE.parents[1] / "sp4_33_20261221/data/cartan.txt").read_text().splitlines()
    ):
        t, y, stable, rank = v.split()
        cartan[t, int(y)] = int(rank)
    gains = read(marked / "gains.csv")
    assert len(shifts) == 50 and len(gains) == 19
    extra = Counter()
    weighted = Counter()
    for v in gains:
        t, y, r, g = v["source"], int(v["Y"]), int(v["valuation"]), v["group"]
        s, m = v["target"], int(v["length"])
        matches = [
            w
            for w in shifts
            if w["input"] == t
            and int(w["Y"]) == y
            and int(w["order"]) == r
            and w["target"] == s
            and int(w["length"]) == m
        ]
        assert len(matches) == 1 and int(matches[0][g + "_outside"]) > 0
        extra[g, t, y] += 1
        assert extra[g, t, y] == 1
        degree = Counter()
        for a, n in weights.content(weights.shape(t)):
            j = weights.charges(a, y)[0]
            degree[j] += n
            weighted[g, j] += n
        assert sum(degree.values()) == int(v["total"])
        for j in range(28, 34):
            assert degree[j] == int(v["j" + str(j)])

    groups = ("SO9", "Sp4")
    exceptions = {}
    for (t, y), v in sorted(rows.items()):
        diag = int(v["plane_lower"])
        lo, hi = [int(v[g + "_leading"]) + extra[g, t, y] for g in groups]
        assert lo == hi and lo >= diag
        if lo == diag:
            continue
        assert lo - diag == (2 if t == "FEE" and y == 14 else 1)
        assert len(t) < 4 or t[3] == "A"
        k = t + "-" + str(y)
        n = int(v["stable"]) - lo
        assert n == EXPECT[k] + int(k == "FFCA-14")
        exceptions[k] = n
        print(k, "diagonal", diag, "Laurent", lo, "common", n)
    assert exceptions.keys() == EXPECT.keys()
    earlier = 0
    for v in shifts:
        t, y = v["target"], int(v["length"])
        r = int(v["order"])
        assert len(t) > 3 and t[3] == "B"
        for g in groups:
            marked_rank = int(v[g + "_after"]) - int(v[g + "_outside"])
            if (t, y) in rows:
                assert int(rows[t, y]["plane_lower"]) == marked_rank
            assert cartan[t, y] == marked_rank
            for w in gains:
                if w["group"] == g and w["target"] == t and int(w["length"]) == y:
                    earlier += int(w["valuation"]) < r
    assert earlier == 0
    print("destinations", len(shifts), "earlier collisions", earlier)

    balance = Counter()
    for v in read(marked / "levels.csv"):
        j = int(v["j"])
        b, c = [weighted[g, j] for g in groups]
        rank = int(v["Laurent_rank"])
        assert b == int(v["SO9_double"]) and c == int(v["Sp4_simple"])
        assert int(v["SO9_leading"]) + b == int(v["Sp4_leading"]) + c == rank
        assert int(v["input"]) - rank == int(v["relations"])
        assert rank + int(v["quotient"]) == int(v["survivors"])
        assert j >= 30 or int(v["quotient"]) == 0
        balance.update(
            {
                "poles2": b,
                "units": rank - b - c,
                "zeros": c,
                "relations": int(v["relations"]),
                "outside": int(v["quotient"]),
            }
        )
        if b or c:
            print("level", j, "relative orders -2 0 1", b, rank - b - c, c)
    print(dict(balance))
    assert balance == dict(
        poles2=23, units=118841076, zeros=6731, relations=8497166, outside=986
    )
    assert balance["zeros"] - 2 * balance["poles2"] == 6685


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    main()
