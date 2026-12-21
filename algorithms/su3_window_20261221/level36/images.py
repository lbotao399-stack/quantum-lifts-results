"""Classify the stable and proper images after signed rank saturation."""

from lowering import kernels, lifts, signed_dim
from parent_columns import CASES
from window import code, shape, vertical


def supplement(rows, work, cartan):
    expected = {(s, y): (b, len(v)) for s, y, b, v in CASES}
    assert len(expected) == len(CASES)
    for line in (work / "supp/result").read_text().splitlines():
        s, *rest = line.split()
        y, n, extra, augmented = map(int, rest)
        b, count = expected.pop((s, y))
        assert extra == count
        t = shape(s)
        r = rows[t]
        rank = r["rank_by_sign"][y - 1][b]
        h = signed_dim(r, y, b)
        assert rank + h == augmented, (s, y, rank, h, augmented)
        if y == 9:
            data = (work / "cart" / (s + ".relations")).read_text().splitlines()
            assert data[-2] == "bound = " + str(cartan[t, y])
            assert h - cartan[t, y] == (1 if s == "CCCBBAA" else 2)
        elif y == 11:
            assert n > 0 and extra == 0 and b == 1
        else:
            assert n == 0 and extra >= h and b != y % 2
        print("Closed columns", s, y, n, extra, "ranks", rank, augmented, "gain", h)
    assert not expected


def classify(rows, new, cartan):
    # Only lower-level factors can occur in a product at the new level.
    for t in set(rows) - new:
        v = rows[t]
        assert not any(v["opposite"][:10])
        assert v["H"][:6] == v["stable"][:6]
        # Every proper length-eleven product on FFF comes from two
        # subdiagrams of FFF of lengths at most nine.
        if len(t) <= 3 and all(n <= 6 for n in t):
            assert v["H"][:10] == v["stable"][:10]
        if t:
            assert v["H"][0] == v["H"][1] == 0
    for t in sorted(new):
        r = rows[t]
        s, d = code(t), sum(t)
        r["stable"], r["products"], r["proper_by_sign"] = [], [], []
        for y, h in enumerate(r["H"]):
            b = y % 2
            ordinary = h - r["opposite"][y]
            stable = cartan[t, y] + len(kernels(t, y))
            if y == 11 and s in ("EEEB", "EEEAA", "FEDAA"):
                stable = ordinary  # full augmented stable rank
            more = 0
            if y == 7:
                more = int(vertical(shape("BBBBB"), t))
            if y == 9:
                more = {"CCCBBAA": 1, "DCBBBAA": 2}.get(s, len(lifts(t, 9, 1)))
            if y == 11 and s == "FFF":
                more = 1
            assert ordinary == stable + more, (s, y, ordinary, stable, more)
            p = [0, 0]
            basic = int(y in (2, 3) and t == (y,) + (1,) * (d - y))
            p[b] = stable - basic + (more if y == 9 else 0)
            if y >= 12 and r["opposite"][y]:
                assert (s, y) in {
                    ("GDDB", 12),
                    ("HEE", 12),
                    ("IED", 12),
                    ("JDD", 12),
                    ("JDD", 13),
                }
                if (s, y) == ("JDD", 12):
                    assert lifts(t, 12, 1) == ["IDD"] and r["opposite"][12] == 1
                p[1 - b] = r["opposite"][y]
            assert all(0 <= p[i] <= signed_dim(r, y, i) for i in (0, 1))
            r["stable"].append(stable)
            r["products"].append(sum(p))
            r["proper_by_sign"].append(p)
