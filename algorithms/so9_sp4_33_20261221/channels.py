"""Independently bound first ranks, every residual target and every possible marked shift."""

from collections import Counter, defaultdict
import csv
from compare import ROOT, SP, code, shape, shifted
from saturation import output


def key(t, y):
    m = sum(t[3:])
    return tuple(2 * i + m for i in (t + (0,) * 3)[:3]) + (t[3:].count(1), sum(t) - y)


def verify(so, sp, record):
    diag = Counter({((), 0): 1})
    for line in (SP / "data/cartan.txt").read_text().splitlines():
        s, y, h, n = line.split()
        diag[shape(s), int(y)] = int(n)
    incoming = Counter()
    outgoing = Counter()
    with (ROOT / "data/first.csv").open() as f:
        for r in csv.DictReader(f):
            s, u, y, k, h, m = r.values()
            t = shape(s)
            y, k, h, m = map(int, (y, k, h, m))
            assert shape(u) == shifted(t) and 0 < h <= k and m >= h
            assert not outgoing[t, y]
            assert k == so[t]["H"][y] - so[t]["stable_image"][y]
            outgoing[t, y] = h
            incoming[shape(u), y] += h
    index = defaultdict(set)
    B = Counter()
    C = Counter()
    outside = Counter()
    rows = []
    for t, v in sp.items():
        w = so[t]
        assert v["stable"] == w["stable"]
        for y, h in enumerate(v["H"]):
            index[key(t, y)].add((t, y))
            bo = w["H"][y] - w["stable_image"][y] - outgoing[t, y]
            co = h - v["stable_image"][y]
            B[t, y] = w["H"][y] - incoming[t, y] - outgoing[t, y]
            C[t, y] = h
            assert B[t, y] - bo >= diag[t, y] and h - co >= diag[t, y]
            if bo:
                outside["SO9", t, y] = bo
            if co:
                outside["Sp4", t, y] = co
            if (
                bo + co
                or incoming[t, y] + outgoing[t, y]
                or v["stable_image"][y] != B[t, y] - bo
                or min(B[t, y] - bo, h - co) > diag[t, y]
            ):
                rows.append(
                    [
                        code(t),
                        y,
                        v["stable"][y],
                        diag[t, y],
                        w["H"][y],
                        incoming[t, y],
                        outgoing[t, y],
                        B[t, y],
                        B[t, y] - bo,
                        bo,
                        h,
                        h - co,
                        co,
                    ]
                )
    output(
        "comparison.csv",
        "shape Y stable plane_lower SO9_classical incoming outgoing SO9_after SO9_leading SO9_outside Sp4_after Sp4_leading Sp4_outside",
        sorted(rows),
        record,
    )
    assert sum(outside.values()) == 31 and len(outside) == 30
    paths = []
    special = []
    for (g, t, y), h in sorted(outside.items()):
        *k, d = key(t, y)
        found = set()
        for i in range(-t[3:].count(2), t[2] - 1):
            u = shifted(t, i) if i >= 0 else tuple(x - i for x in t[:3]) + t[3 - i :]
            m = y + 1 - i
            if m < 0 or m > sum(u):
                continue
            found.add((u, m))
            n = (B if g == "SO9" else C)[u, m]
            if n > diag[u, m]:
                special.append((g, code(t), y, i, code(u), m, n))
            paths.append((g, code(t), y, h, i, code(u), m, n, diag[u, m]))
        assert found == index[(*k, d - 1)], (g, code(t), y, found, index[(*k, d - 1)])
    assert special == [("Sp4", "GCCB", 11, 1, "FBBBB", 11, 1)]
    print(
        "physical target tests",
        len(paths),
        "nonempty",
        sum(bool(v[-2]) for v in paths),
        "translation",
        special,
    )
    output(
        "partners.csv",
        "group source Y outside shift target length final plane_lower",
        paths,
        record,
    )
    candidates = []
    for t, v in sp.items():
        if len(t) < 3:
            continue
        for y, S in enumerate(v["stable"]):
            kb = S - B[t, y] + outside["SO9", t, y]
            kc = S - v["stable_image"][y]
            if not kb + kc:
                continue
            for i in range(1, t[2] - 1):
                u = shifted(t, i)
                m = y - i
                if kb * B[u, m] + kc * C[u, m] == 0:
                    continue
                assert key(t, y) == key(u, m)
                candidates.append(
                    (
                        code(t),
                        y,
                        kb,
                        kc,
                        i,
                        code(u),
                        m,
                        B[u, m],
                        C[u, m],
                        outside["SO9", u, m],
                        outside["Sp4", u, m],
                    )
                )
    print("marked shifts", len(candidates))
    output(
        "marked-shifts.csv",
        "input Y SO9_relations Sp4_relations order target length SO9_after Sp4_after SO9_outside Sp4_outside",
        sorted(candidates),
        record,
    )
    assert B[shape("GCCAA"), 12] == C[shape("GCCAA"), 12] == 398
    assert not any(s[5] == "GCCAA" for s in candidates)
    assert outside["SO9", shape("GCCAA"), 12] == outside["Sp4", shape("GCCAA"), 12] == 1
    assert [
        B[shape(t), y] for t, y in [("EEEA", 14), ("DDDBA", 13), ("CCCBBA", 12)]
    ] == [26, 0, 2]
    assert [
        C[shape(t), y] for t, y in [("EEEA", 14), ("DDDBA", 13), ("CCCBBA", 12)]
    ] == [27, 0, 1]
