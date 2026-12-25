"""Confirm the grading bounds used to remove lift ambiguity."""

from collections import Counter
from csv import DictReader
import gzip, json
from build import ALG
from basis import load, ker, take, find, piv

B = ALG / "so7_window_20261221/level30/data"
C = ALG / "sp3_window_20261221/level30/data"


def rows(t):
    return "".join(chr(64 + i) for i in t)


def partitions(n, maxrow):
    if not n:
        yield ()
    for i in range(1, min(n, maxrow) + 1):
        for q in partitions(n - i, i):
            yield (i,) + q


def check():
    rank = Counter()
    ambient = Counter()
    for l in (C / "cartan.txt").read_text().splitlines():
        t, y, n, h = l.split()
        rank[t, int(y)] = int(h)
        ambient[t, int(y)] = int(n)
    first = Counter()
    with (B / "arrows.csv").open() as f:
        for q in DictReader(f):
            for label in ("source", "target"):
                first[q[label], int(q["length"])] += int(q["rank"])
    assert ambient["DCCB", 10] == rank["DCCB", 10] == 6
    assert not ambient["CBBBB", 9]
    for folder, g, top in [(B, "so7", 12), (C, "sp3", 11)]:
        with gzip.open(folder / (g + ".json.gz")) as f:
            D = {rows(t["t"]): t for t in json.load(f)}

        def final(t, y):
            return D[t]["H"][y] - (first[t, y] if g == "so7" else 0)

        count = 0
        for d in range(3, top):
            y = d - 2
            for t in partitions(d, d):
                if len(t) > 3 and t[3] > 2:
                    continue
                assert 2 * d + sum(t[3:]) <= 30
                name = rows(t)
                assert final(name, y) == rank[name, y]
                count += 1
        if g == "so7":
            assert final("DCCB", 10) == 7 and first["DCCB", 10] == 1
        else:
            assert final("CBBBB", 9) == 1
        for t, x in [("FCCB", 19), ("EDCB", 13)]:
            assert final(t, 12) == D[t]["stable_image"][12] == x
        for v in ["DCBBB", "EBBBB"]:
            assert final(v, 11) == 1 and D[v]["stable"][11] == 0
        print(g, "lower diagrams with injective diagonal", count)
    with gzip.open(B / "physical.csv.gz", "rt") as f:
        a = list(DictReader(f))
    assert len(a) == 51784
    q = [v for v in a if int(v["outside"]) and int(v["j"]) <= 26]
    assert len(q) == 3
    for v in q:
        assert [
            int(v[k])
            for k in (
                "j",
                "SO7_after",
                "Sp3_after",
                "diagonal",
                "Laurent_image",
                "outside",
            )
        ] == [26, 9366, 9366, 9356, 9365, 1]
    assert sum(int(v["SO7_after"]) for v in a if 0 < int(v["j"]) <= 4) == 6
    assert sum(int(v["SO7_after"]) for v in a if 0 < int(v["j"]) < 4) == 0
    print("lowest factors", len(q), 6)
    A = take(load("r3/DCCB-10"), find("DCCB-10"))
    assert piv(A) == [0, 1, 2, 4, 5, 8]
    for tag in ["FCCB", "EDCB"]:
        S = take(load(tag + ".quot"), range(2, 15))
        assert not S * ker(A)
        assert len(piv(S)) == 6
    print("six lift changes per channel, seven vanishing inputs")
