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
    for side, n in (("SO9", 1), ("Sp4", 2)):
        yield side, shape("FECB"), 14, 1, n, shape("EDBBB")
    yield "Sp4", shape("GFD"), 14, 1, 1, shape("FECB")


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
    leading = {}
    for side, tab, base in [("SO9", so, "FCCB"), ("Sp4", sp, "EBBBB")]:
        outside = Counter()
        further = []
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
                leading[side, t, y] = lead
                assert start >= combined >= lead >= plane[t, y] >= 0
                if level(t) == 34 and combined != plane[t, y]:
                    assert (code(t), y, combined, plane[t, y]) in (
                        ("GFD", 14, 303, 302),
                        ("FECB", 14, 191, 189),
                    )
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
                        assert 0 <= jl <= 9
                if start > lead and len(t) >= 3:
                    for r in range(1, t[2] - 1):
                        if y < r:
                            continue
                        u = shift(t, r)
                        assert level(u) == level(t) and m == pieri(u)
                        if level(t) == 34 and r >= 2:
                            target = tab[u]["stable_image"][y - r] - (
                                into[u, y - r] if side == "SO9" else 0
                            )
                            assert target == plane[u, y - r]
                            assert not outputs[side, u, y - r]
                        further.append((t, y, r, u, y - r))
        expected = (
            [("FCCB", 12), ("DCCBB", 12), ("FDCB", 12)]
            if side == "SO9"
            else [("CBBBBB", 11), ("EBBBB", 11), ("ECBBB", 11)]
        )
        assert outside == {(shape(s), y): 1 for s, y in expected}
        tests = {(code(t), y, r, code(u)) for t, y, r, u, z in further if outside[u, z]}
        assert tests == (
            {("FEE", 14, 2, "DCCBB")}
            if side == "SO9"
            else {
                ("FEE", 14, 3, "CBBBBB"),
                ("DCCBB", 12, 1, "CBBBBB"),
                ("FCCB", 12, 1, "EBBBB"),
                ("FDCB", 12, 1, "ECBBB"),
            }
        )
        print(side, "previous exclusions", sorted(tests))
        a = shape(base)
        start = 12 if side == "SO9" else 11
        assert level(a) == 30
        assert (
            tab[a]["H"][start]
            - tab[a]["stable_image"][start]
            - (out[a, start] if side == "SO9" else 0)
            == 1
        )
        # Only the minimum-level outside class times a quadratic can occur.
        for t, y in outside:
            r = start + 2 - y
            assert r == 2
            if sum(t) + r != sum(a) + 2 or t[3 : 3 + r] != (2,) * r:
                continue
            u = tuple(x + r for x in t[:3]) + t[3 + r :]
            assert shift(u, r) == t
            assert not (len(a) <= len(u) and all(x <= b for x, b in zip(a, u)))
            print(
                side,
                "mixed excluded",
                base,
                "cannot occur inside",
                code(u),
                "for",
                code(t),
            )
        print(
            side,
            "remaining",
            [(code(t), y, h, pieri(t)) for (t, y), h in sorted(outside.items())],
        )
    print(
        "2JL input SO9_leading simple double Sp4_leading simple common_rank relations outside"
    )
    for j in range(10):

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
            sum(stats[side, j, k] for j in range(10))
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
        assert a[4] == 30482 and a[6] == 3 and a[4] + a[6] == 30485
        assert a[:4] == (
            [33146, 30480, 1, 1] if side == "SO9" else [33146, 30474, 8, 0]
        )
        print(side, "total", *a)
    overlap = {
        (code(t), y) for t, y in lifted if extra["SO9", t, y] and extra["Sp4", t, y]
    }
    assert overlap == {("FEE", 14), ("FECB", 14)}
    for s in ("FEE", "FECB"):
        assert pieri(shape(s)) == 1
    t = shape("FECB")
    assert (
        plane[t, 14],
        leading["Sp4", t, 14],
        leading["SO9", t, 14],
        lifted[t, 14],
    ) == (189, 189, 190, 191)
    # The FEE lines are disjoint by the lower-level matching-ideal test.
    # Only FECB contributes a common simple zero.
    poles = stats["SO9", 2, "second"]
    zeros = sum(stats["Sp4", j, "first"] for j in range(10)) - 1
    assert (poles, 30482 - poles - zeros, zeros, zeros - 2 * poles) == (1, 30474, 7, 5)
    print(
        "relative orders -2 0 1 and determinant",
        poles,
        30482 - poles - zeros,
        zeros,
        zeros - 2 * poles,
    )


if __name__ == "__main__":
    check()
