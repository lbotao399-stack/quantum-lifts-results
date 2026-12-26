"""Check simultaneous bounds, including possible collisions and lowerings."""

from collections import Counter
from dataclasses import dataclass
from data34 import (
    C,
    HERE,
    MARKED,
    NEW,
    PLANE,
    PREVIOUS,
    diagram,
    horizontal,
    level,
    name,
    rows,
    source,
    target,
    value,
    vertical,
)
from states34 import states


@dataclass(frozen=True)
class Divisor:
    group: str
    t: tuple
    y: int
    order: int
    h: int

    @property
    def u(self):
        return target(self.t, self.order)


def known():
    """Each old input and each new translation. Two separate direct minors at FECB."""
    out = []
    for v in rows(MARKED / "data/gains.csv"):
        a = Divisor(
            v["group"], diagram(v["source"]), int(v["Y"]), int(v["valuation"]), 1
        )
        assert name(a.u) == v["target"] and a.y - a.order == int(v["length"])
        out.append(a)
    for s in ("FFE", "GEE"):
        t = diagram(s)
        for g, i in [("SO9", 2), ("Sp4", 1)]:
            assert vertical(diagram("FEE"), t)
            assert vertical(target(diagram("FEE"), i), target(t, i))
            out.append(Divisor(g, t, 14, i, 1))
    for t in NEW:
        if target(t) and vertical(diagram("GBBB"), target(t)):
            assert vertical(diagram("HCC"), t)
            out.append(Divisor("Sp4", t, 12, 1, 1))
    assert {name(d.t) for d in out if d.y == 12 and d.t in NEW} == {"HCCAA", "IDD"}
    out.append(Divisor("SO9", diagram("FECB"), 14, 1, 1))
    out.append(Divisor("Sp4", diagram("FECB"), 14, 1, 2))
    return out


def deletion():
    runs = {}
    for line in (HERE / "relations34.txt").read_text().splitlines():
        row = line.split()
        if row[0] == "deletion":
            if len(row) == 4:
                assert row[2:] == ["1613", "47213491"]
                runs[row[1]] = data = ({}, {})
            else:
                _, a, b, x, y, z, k = row
                t, u = diagram(a), diagram(b)
                assert horizontal(u, t) and sum(t) - sum(u) == 2
                assert int(x) == value(C, t, 14, "stable") - PLANE[t, 14]
                assert 0 < int(k) <= int(x) - int(y)
                assert int(z) == data[0][b + "-12"]
                data[1][t] = int(k)
        if row[:2] == ["rank", "3"]:
            data[0][row[2]] = int(row[-2])
    assert list(runs) == ["251", "239"] and runs["251"] == runs["239"]
    z = runs["251"][1]
    assert z.pop(diagram("FECB")) == 1
    return [Divisor("Sp4", t, 14, 1, k) for t, k in z.items()]


def generated():
    out = Counter()
    for line in (HERE / "relations34.txt").read_text().splitlines():
        row = line.split()
        if row[:2] != ["rank", "4"]:
            continue
        a, b = row[2].split("-")
        t, y = diagram(a), int(b)
        if t not in NEW:
            continue
        d, k, h = map(int, [row[3], row[4], row[6]])
        assert d == value(C, t, y, "stable") and k == d - PLANE[t, y]
        out[t, y, h] += 1
    assert set(out.values()) == {2}
    return {(t, y): h for t, y, h in out}


def two_zeros_at_length12(div, show):
    # The last input of excess five needs no five-packet plane calculation.
    # Every subshape used below is nonrow at this length.
    root = diagram("HCC")
    bottom = {}
    for t in sorted(C, key=lambda t: (sum(t), t)):
        if sum(t) < 12 or len(t) > 3 or any(i > j for i, j in zip(t, root)):
            continue
        assert len(t) > 1 and t not in NEW
        h = C[t]["stable"][12] - div[t, 12]
        k = h - sum(z for s, z in bottom.items() if vertical(s, t))
        assert k >= 0
        bottom[t] = k
        if show:
            print("length 12 relation", name(t), h, k)
    assert bottom[root] == 1 and vertical(root, diagram("IDD"))
    assert C[diagram("IDD")]["stable"][12] - div[diagram("IDD"), 12] == 1
    # Independent regeneration from the four-plane kernels with only
    # translations and products at HCCAA.
    h = diagram("HCCAA")
    z = [
        r.split()
        for r in (HERE / "weakrelations.txt").read_text().splitlines()
        if r.startswith("rank 4 HCCAA-12 ")
    ]
    assert z == [["rank", "4", "HCCAA-12", "1116", "32", "-", "31", "1"]] * 2
    assert C[h]["stable"][12] - div[h, 12] == 31


def primaries(quotient, show):
    # Translation check in the quotient by all marked expressions.
    for g, tab in quotient.items():
        bottom = {}
        for (t, y), h in sorted(tab.items(), key=lambda e: (sum(e[0][0]), e[0])):
            b = h - sum(m for (s, j), m in bottom.items() if y == j and vertical(s, t))
            assert b >= 0
            if b:
                bottom[t, y] = b
        if show:
            print("outside", g, *[(name(t), y, h) for (t, y), h in tab.items() if h])
            print("bottom", g, *[(name(t), y, h) for (t, y), h in bottom.items()])
        assert all(b == 1 for b in bottom.values())
        assert {(name(t), y) for t, y in bottom} == (
            {("FCCB", 12), ("GCCAA", 12), ("DCCBB", 12), ("HCCB", 14), ("GDCB", 14)}
            if g == "SO9"
            else {
                ("EBBBB", 11),
                ("GCCAA", 12),
                ("CBBBBB", 11),
                ("GBBBB", 13),
                ("FCBBB", 13),
            }
        )
    # The two new bottoms are exactly the two nonzero mixed quotient products.
    for a, b in [("HCCB", "GBBBB"), ("GDCB", "FCBBB")]:
        t = diagram(a)
        assert name(target(t)) == b and horizontal(diagram("FCCB"), t)
        assert horizontal(diagram("EBBBB"), target(t))


def check(G, show=False):
    gains = known() + deletion()
    removed = Counter()
    extra = Counter()
    paid = Counter()
    for d in gains:
        g, t, y, i, u = d.group, d.t, d.y, d.order, d.u
        assert u and source(u if i == 1 else source(u)) == t
        assert level(t) == level(u)
        assert (g, t, y) not in extra and (g, u, y - i) not in removed
        extra[g, t, y] = removed[g, u, y - i] = d.h
        paid[g, u, y - i] = i
    # Upper bounds from generated relations at all extra inputs in length 14.
    gen = generated()
    residual = set()
    div = Counter()
    quotient = {g: Counter() for g in G}
    shifts = set()
    for (t, y), b in G["SO9"].items():
        k = value(C, t, y, "stable")
        c = G["Sp4"][t, y]
        h = b.leading + extra["SO9", t, y]
        assert c.leading + extra["Sp4", t, y] == h
        assert k >= h >= PLANE[t, y]
        div[t, y] = h
        if t in NEW and h > PLANE[t, y]:
            if y == 14:
                assert gen[t, y] == k - h
            else:
                assert y == 12 and name(t) in ("IDD", "HCCAA")
            if show:
                print(
                    "input", name(t), y, k, PLANE[t, y], b.leading, c.leading, h, k - h
                )
        for g, s in [("SO9", b), ("Sp4", c)]:
            q = s.outside - removed[g, t, y]
            assert q >= 0
            quotient[g][t, y] = q
            if k == s.leading or len(t) < 3:
                continue
            for i in range(1, min(t[2] - 1, y + 1)):
                u = target(t, i)
                m = G[g][u, y - i]
                if not m.after:
                    continue
                shifts.add((name(t), y, i, name(u), y - i))
                # A liftable relation held constant has zero residual in any
                # earlier image because that image injects on the Cartan.
                assert PLANE[u, y - i] == m.leading, (name(t), y, i, name(u), y - i)
                assert not paid[g, u, y - i] or paid[g, u, y - i] >= i
                if t in NEW and m.outside and (t, y) not in gen:
                    residual.add((g, name(t), y, i, name(u), y - i))
    assert residual == {
        ("Sp4", "DDCBB", 12, 1, "CCBBBB", 11),
        ("Sp4", "ECCBB", 12, 1, "DBBBBB", 11),
        ("Sp4", "FDDB", 12, 1, "ECCBB", 11),
        ("Sp4", "GDCB", 12, 1, "FCBBB", 11),
        ("Sp4", "HCCAA", 12, 1, "GBBBAA", 11),
        ("Sp4", "IDD", 12, 1, "HCCB", 11),
    }, residual
    for g, s, y, i, u, z in residual:
        bottom = next(
            a for a in ["GBBB", "CBBBBB", "EBBBB"] if vertical(diagram(a), diagram(u))
        )
        assert bool(removed[g, diagram(u), z]) == (bottom == "GBBB")
        assert G[g][diagram(u), z].outside == 1
    assert {x for x in shifts if level(diagram(x[0])) <= 33} == {
        (r["input"], int(r["Y"]), int(r["order"]), r["target"], int(r["length"]))
        for r in rows(PREVIOUS / "marked-shifts.csv")
    }
    if show:
        print("nonempty shifts", len(shifts), "new", len(shifts) - 50)
        for d in gains:
            if d.t in NEW:
                print(
                    "gain",
                    d.group,
                    name(d.t),
                    d.y,
                    d.order,
                    name(d.u),
                    d.y - d.order,
                    d.h,
                )
    two_zeros_at_length12(div, show)
    primaries(quotient, show)
    return gains, div, quotient


if __name__ == "__main__":
    check(states(), show=True)
