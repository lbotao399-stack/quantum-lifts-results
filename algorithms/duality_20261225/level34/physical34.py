"""Physical labels without a sign or an order bound on the change in dots."""

from collections import Counter, defaultdict
from data34 import (
    C,
    HERE,
    PLANE,
    PREVIOUS,
    diagram,
    level,
    name,
    rows,
    target,
    vertical,
)
from states34 import states
from marked34 import check


def key(t, y):
    m = sum(t[3:])
    return tuple(2 * i + m for i in (t + (0,) * 3)[:3]) + (t[3:].count(1), sum(t) - y)


def top_index():
    index = defaultdict(list)
    for t in sorted(C):
        for y in range(1 + sum(t)):
            k = key(t, y)
            assert sum(k[:3]) == level(t)
            index[k].append((t, y))
    return index


def same(index, t, y, e):
    *k, d = key(t, y)
    v = set(index.get((*k, d + e), []))
    # Independent derivation by adding or removing pairs of dots.
    direct = set()
    for i in range(-t[3:].count(2), t[2] - 1):
        u = target(t, i) if i > 0 else tuple(x - i for x in t[:3]) + t[3 - i :]
        m = y - e - i
        if 0 <= m <= sum(u):
            direct.add((u, m))
    assert direct == v, (t, y, e, direct, v)
    yield from sorted(v)


def partners(index, G):
    old = set()
    for g, tab in G.items():
        paths = []
        special = set()
        for (t, y), z in sorted(tab.items()):
            if not z.outside:
                continue
            for u, m in same(index, t, y, -1):
                d = tab[u, m].after
                p = PLANE[u, m]
                if level(t) < 34:
                    old.add(
                        tuple(
                            map(
                                str,
                                (g, name(t), y, z.outside, y + 1 - m, name(u), m, d, p),
                            )
                        )
                    )
                    continue
                paths.append((t, y, u, m, d, p))
                if d > p:
                    special.add((name(t), y, name(u), m))
                    print(
                        "state",
                        g,
                        name(t),
                        y,
                        z.outside,
                        "shift",
                        y + 1 - m,
                        name(u),
                        m,
                        d,
                        p,
                    )
        print(
            g,
            "choices",
            len(paths),
            "nonempty",
            sum(bool(d) for *_, d, p in paths),
            "with kernel",
            len(special),
        )
        if g == "SO9":
            assert special == {
                ("FDDB", 12, "ECCBB", 12),
                ("FDDB", 12, "GEE", 14),
                ("GDCB", 12, "HED", 14),
            }
            parents = {"FDDB": "FCCB", "GDCB": "FCCB"}
        else:
            assert special == {
                ("ECCBB", 11, "DBBBBB", 11),
                ("ECCBB", 11, "FDDB", 13),
                ("ECCBB", 11, "GEE", 14),
                ("FCBBB", 11, "GDCB", 13),
                ("FECB", 13, "EDBBB", 13),
                ("HCCB", 13, "GBBBB", 13),
                ("GDCB", 13, "FCBBB", 13),
            }
            parents = {"ECCBB": "EBBBB", "FCBBB": "EBBBB", "FECB": "FEBB"}
        for tag, y, _, _ in special:
            if tag in parents:
                u = diagram(parents[tag])
                assert vertical(u, diagram(tag)) and level(u) < 34
                assert tab[diagram(tag), y].outside == tab[u, y].outside == 1
            else:
                assert (
                    g == "Sp4"
                    and tag in ["GDCB", "HCCB"]
                    and tab[diagram(tag), y].outside == 2
                )
    assert old == {tuple(r.values()) for r in rows(PREVIOUS / "partners.csv")}


def bounds():
    seen = {}
    for line in (HERE / "weakrelations.txt").read_text().splitlines():
        a = line.split()
        if a[0] == "planes" and a[2] == "7":
            seen[int(a[1])] = f = {}
        if a[:2] == ["rank", "4"]:
            t, y = a[2].split("-")
            f[diagram(t), int(y)] = tuple(map(int, (a[3], a[4], a[6])))
    assert list(seen) == [251, 239] and seen[251] == seen[239]
    return seen[251]


def multiplication(index, G, lower):
    gains, div, quot = check(G)
    known = Counter()
    for d in gains:
        known[d.group, d.t, d.y] += d.h
    tested = set()
    for g, tab in G.items():
        for (t, y), n in sorted(quot[g].items()):
            if level(t) != 34 or not n:
                continue
            assert n == 1
            for u, m in same(index, t, y, 0):
                v = C[u]["stable"][m]
                kernel = v - tab[u, m].leading
                if not kernel:
                    continue
                assert m % 2 == 0
                r = known[g, u, m]
                h = v - div[u, m]
                assert kernel == r + h
                assert lower[u, m] == (v, v - PLANE[u, m], h)
                tested.add((u, m))
                print(
                    "product",
                    g,
                    name(t),
                    y,
                    "from",
                    name(u),
                    m,
                    "shift",
                    m - y,
                    "free",
                    v,
                    "leading kernel",
                    kernel,
                    "used",
                    r,
                    "generated",
                    h,
                )
    assert tested == {(t, y) for t, y in lower if level(t) == 34}
    print("distinct extra input tests", len(tested))


def main(G):
    i = top_index()
    print(
        len(C),
        "diagrams",
        sum(map(len, i.values())),
        "positions",
        len(i),
        "physical labels",
    )
    partners(i, G)
    multiplication(i, G, bounds())


if __name__ == "__main__":
    main(states())
