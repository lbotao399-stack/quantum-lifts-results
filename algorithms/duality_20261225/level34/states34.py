"""First-state bounds and residual shifts, every Taylor module through 34."""

from collections import Counter
from dataclasses import dataclass
from data34 import (
    B,
    C,
    NEW,
    OPEN,
    PLANE,
    ODD,
    HERE,
    PREVIOUS,
    name,
    diagram,
    value,
    rows,
    level,
    old_first,
    source,
    target,
    vertical,
)
from open34 import fields, finite, determinant


@dataclass(frozen=True)
class State:
    classical: int
    incoming: int
    outgoing: int
    stable: int

    @property
    def after(self):
        return self.classical - self.incoming - self.outgoing

    @property
    def outside(self):
        return self.classical - self.stable - self.outgoing

    @property
    def leading(self):
        return self.stable - self.incoming


def low():
    f = Counter()
    for s in (HERE / "arrows12.txt").read_text().splitlines()[3:-1]:
        tag, end, y, b = s.split()
        t = diagram(tag)
        y, b = int(y), int(b)
        assert t in NEW and name(target(t)) == end and b > 0 and not f[t, y]
        f[t, y] = b
    assert [sum(b for (t, i), b in f.items() if i == y) for y in (10, 12)] == [3, 104]
    return f


def lengths14(p, lines):
    out = Counter()
    simple = []
    paired = []
    single = []
    terminals = []
    for r in lines:
        if r[0] == "pair":
            t = diagram(r[1])
            c, l, d, h = map(int, r[2:])
            assert c >= l + h and d <= h and l == B[t]["ideal_H"][14]
            simple.append((name(t), c, l, d, h))
            out[t] = h
        if r[0] == "terminal":
            terminals.append(r[1])
        if r[0] == "one":
            one = int(r[1])
            assert r[2] == "/" and one == int(r[3])
        if r[0] == "ranks":
            t = diagram(r[1])
            assert r[2::2] == ["restricted", "drops", "projected", "augmented"]
            z, d, v, h = map(int, r[3::2])
            before = {q: n for i, q, n in B[t]["checks"]["graded"] if i + q == 2}
            assert z == v and before[0] == v - d and one == before[1]
            assert sum(before.values()) == B[t]["ideal_H"][14]
            assert B[t]["stable"][14] - B[t]["stable_image"][14] == B[t]["ideal_H"][14]
            single = []
        if r[0] == "primary":
            assert 0 < int(r[1]) <= h - v
        if r[0] == "single":
            assert r[1] == ["DBBB", "FBBB"][len(single)]
            single.append(int(r[2]))
        if r[0] == "sample":
            assert r[1] == name(t) and int(r[2]) == h - v and len(single) == 2
            assert r[h - v + 4] == "entries"
            e = determinant(list(map(int, r[h - v + 5 :])), h - v)
            assert e % p
            out[t] = h - v + sum(single)
            paired.append((name(t), one, z, d, v, h, *single))
        if r[1:2] == ["final"]:
            assert (
                r[0] == name(t) and int(r[2]) == p and list(map(int, r[-2:])) == [v, h]
            )
    assert terminals == ["DDBB", "FBBB", "HBBB"] * 4
    assert simple == [
        ("ECCBB", 16, 5, 1, 1),
        ("EDBBAA", 28, 7, 1, 1),
        ("FCBBAA", 38, 7, 3, 3),
        ("FCBBB", 25, 15, 3, 4),
        ("GBBBAA", 34, 5, 3, 4),
        ("GBBBB", 14, 9, 2, 4),
    ]
    assert paired == [
        ("HCCB", 37, 30, 0, 30, 34, 1, 1),
        ("GDCB", 79, 51, 3, 51, 53, 1, 1),
        ("GEBB", 63, 40, 0, 40, 41, 0, 0),
        ("EEDB", 26, 14, 2, 14, 15, 0, 0),
    ]
    return out


def first(path=HERE / "matrices34.txt"):
    a, b = [lengths14(p, v) for p, v in fields(path).items()]
    assert a == b
    f = old_first()
    initial = Counter()
    for (s, y), v in sorted(f.items(), key=lambda e: sum(e[0][0])):
        if y == 14:
            t = target(s)
            initial[t] = v - sum(h for u, h in initial.items() if vertical(u, t))
            assert initial[t] >= 0
    for tag, v in [("HDBB", 1), ("ICBB", 2)]:
        t = diagram(tag)
        a[t] = sum(h for u, h in initial.items() if vertical(u, t))
        assert a[t] == v
    # Previously established controls, including their outgoing partners.
    a[diagram("FECB")] = 3
    a[diagram("EDBBB")] = 1
    f.update(low())
    for t, h in a.items():
        s = source(t)
        assert t in NEW and h and s and not f[s, 14]
        f[s, 14] = h
    f[diagram("KCC"), 16] = 1
    return f


def compare(orth, f, show=False):
    assert set(C) <= set(orth) and len(NEW) == 92
    G = {"SO9": {}, "Sp4": {}}
    summary = Counter()
    for t in sorted(C):
        assert orth[t]["stable"] == C[t]["stable"]
        for y, v in enumerate(C[t]["H"]):
            a = State(
                value(orth, t, y),
                f[source(t), y],
                f[t, y],
                value(orth, t, y, "stable_image"),
            )
            b = State(v, 0, 0, value(C, t, y, "stable_image"))
            for g, m in zip(G, (a, b)):
                G[g][t, y] = m
                assert m.leading >= PLANE[t, y] and m.outside >= 0, (g, name(t), y, m)
            u = target(t)
            if a.outgoing:
                assert u in C and level(u) == level(t)
            if t not in NEW:
                continue
            if t in OPEN:
                assert not a.outside, (name(t), y, a)
            if u and a.classical > a.stable:
                bnd = value(orth, u, y, "stable_image") - PLANE[u, y]
                # Only use the stable target as a ceiling once its outside
                # part is absent, or when a separate source argument applies.
                cap = value(orth, u, y) - PLANE[u, y]
                if (name(t), y) == ("FDDB", 12):
                    assert vertical(diagram("FCCB"), t) and a.outside == 1
                    cap = min(cap, a.classical - a.stable - 1)
                assert a.outgoing == min(a.classical - a.stable, cap), (
                    name(t),
                    y,
                    a,
                    bnd,
                    cap,
                )
                assert a.outgoing <= bnd
                if show:
                    print(
                        "first",
                        name(t),
                        name(u),
                        y,
                        a.classical - a.stable,
                        cap,
                        a.outgoing,
                    )
            summary[y] += a.outgoing
    for v in rows(PREVIOUS / "comparison.csv"):
        t, y = diagram(v["shape"]), int(v["Y"])
        for g, tab in G.items():
            z = tab[t, y]
            assert [z.after, z.leading, z.outside] == [
                int(v[g + "_" + i]) for i in ("after", "leading", "outside")
            ]
    if show:
        print("new multiplicities", sorted((+summary).items()))
    return G


def remaining(G, show=False):
    data = []
    for g, tab in G.items():
        for (t, y), m in tab.items():
            if not m.outside:
                continue
            # First ranks for SO(9) were already removed.
            for i in range(1 + (g == "SO9"), t[2] - 1):
                u = target(t, i)
                if y + 1 - i < 0:
                    continue
                d = tab[u, y + 1 - i]
                data.append(
                    (g, name(t), y, i, name(u), y + 1 - i, d.after, PLANE[u, y + 1 - i])
                )
    b = [v for v in data if v[0] == "SO9"]
    assert b == [("SO9", "FDDB", 12, 2, "DBBBBB", 11, 0, 0)], b
    sp = rows(ODD / "symplectic/data/states.csv")
    assert set(v[1:] for v in data if v[0] == "Sp4") == {
        (
            v["input"],
            int(v["Y"]),
            int(v["order"]),
            v["target"],
            int(v["length"]),
            int(v["classical"]),
            int(v["plane_rank"]),
        )
        for v in sp
    }
    if show:
        for v in data:
            if level(diagram(v[1])) == 34:
                print("residual", *v)


def states(path=HERE / "matrices34.txt", show=False):
    G = compare(B | finite(path), first(path), show)
    remaining(G, show)
    return G


if __name__ == "__main__":
    states(show=True)
