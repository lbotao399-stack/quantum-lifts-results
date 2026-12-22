"""Count marked ranks and test all possible additional proper products at this compact top."""

import csv
from collections import Counter
from compact import ROOT, SP, shape, code, level, pieri, spectra

BEFORE = ROOT.parent / "so9_sp4_marked_20261221"


def shift(t, r):
    assert len(t) >= 3 and 1 <= r <= t[2] - 2
    return tuple(i - r for i in t[:3]) + (2,) * r + t[3:]


def gains():
    for v in csv.DictReader((BEFORE / "data/gains.csv").open()):
        yield (
            v["group"],
            shape(v["source"]),
            int(v["Y"]),
            int(v["valuation"]),
            1,
            shape(v["target"]),
        )
    yield "Sp4", shape("KCC"), 14, 1, 1, shape("JBBB")


def check():
    so, sp, out, into = spectra()
    plane = Counter()
    for line in (SP / "cartan.txt").read_text().splitlines():
        s, y, n, r = line.split()
        plane[shape(s), int(y)] = int(r)
    allgains = Counter()
    outputs = Counter()
    extra = Counter()
    for side, t, y, r, n, u in gains():
        assert shift(t, r) == u and level(t) == level(u) and pieri(t) == pieri(u)
        assert not allgains[side, t, y, r]
        allgains[side, t, y, r] = n
        outputs[side, u, y - r] += n
        extra[side, t, y] += n
    stats = Counter()
    lifted = {}
    # A single non-translated simple zero at IBBB. Translating to JBBB
    # contracts back with nonzero coefficient 15-(10-1).
    u = shape("IBBB")
    assert outputs["Sp4", u, 13] == 1
    assert [
        t
        for t, v in sp.items()
        if 13 <= sum(t) <= 15
        and len(t) <= len(u)
        and all(x <= y for x, y in zip(t, u))
        and v["H"][13] > v["stable_image"][13]
    ] == [u]
    assert {
        (side, code(t), y, r, z) for (side, t, y, r), z in allgains.items() if pieri(t)
    } == {("Sp4", "ICC", 12, 1, 1), ("Sp4", "KCC", 14, 1, 1)}
    for side, tab in [("SO9", so), ("Sp4", sp)]:
        outside = Counter()
        for t, v in sp.items():
            m = pieri(t)
            if not m:
                continue
            a = tab[t]
            assert a["stable"] == v["stable"]
            for y, h in enumerate(a["H"]):
                jl = sum(t) - y
                lead = a["stable_image"][y] - (into[t, y] if side == "SO9" else 0)
                left = h - a["stable_image"][y] - (out[t, y] if side == "SO9" else 0)
                start = a["stable"][y]
                more = outputs[side, t, y]
                combined = lead + extra[side, t, y]
                assert start >= combined >= lead >= plane[t, y] >= 0
                if level(t) == 34 and combined != plane[t, y]:
                    assert (code(t), y, combined, plane[t, y]) == ("KCC", 14, 275, 274)
                assert left >= more
                if left > more:
                    outside[t, y] = left - more
                assert lifted.setdefault((t, y), combined) == combined
                for k, z in (
                    ("input", start),
                    ("leading", lead),
                    ("first", allgains[side, t, y, 1]),
                    ("second", allgains[side, t, y, 2]),
                    ("image", combined),
                    ("relations", start - combined),
                    ("quotient", left - more),
                ):
                    stats[side, jl, k] += m * z
                    if z:
                        assert 0 <= jl <= 6
        assert not outside
        print(side, "remaining outside marked products", sum(outside.values()))
    print(
        "2JL input SO9_leading simple double Sp4_leading simple common_rank relations outside"
    )
    for j in range(7):

        def get(side, k):
            return stats[side, j, k]

        for k in ("input", "image", "relations", "quotient"):
            assert get("SO9", k) == get("Sp4", k)
        for side in ("SO9", "Sp4"):
            assert get(side, "leading") + get(side, "first") + get(
                side, "second"
            ) == get(side, "image")
        assert not get("Sp4", "second")
        print(
            j,
            get("SO9", "input"),
            get("SO9", "leading"),
            get("SO9", "first"),
            get("SO9", "second"),
            get("Sp4", "leading"),
            get("Sp4", "first"),
            get("SO9", "image"),
            get("SO9", "relations"),
            get("SO9", "quotient"),
        )
    for side in ("SO9", "Sp4"):
        a = [
            sum(stats[side, j, k] for j in range(7))
            for k in (
                "input",
                "leading",
                "first",
                "second",
                "image",
                "relations",
                "quotient",
            )
        ]
        assert a == (
            [7848, 6840, 0, 0, 6840, 1008, 0]
            if side == "SO9"
            else [7848, 6838, 2, 0, 6840, 1008, 0]
        )
        print(side, "total", *a)


if __name__ == "__main__":
    check()
