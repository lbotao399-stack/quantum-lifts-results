"""Small centralizers, compact inputs and rank-three annihilation."""

from collections import Counter
from csv import DictReader
from pathlib import Path
import gzip
import json
from itertools import permutations
from flint import fmpq, fmpq_mat

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[1]


def test_current():
    reference = ALG / "so7_window_20261221/level30/data/outside.csv"
    tops = Counter()
    with reference.open() as f:
        for q in DictReader(f):
            j, x, y, z, jr, e, n = map(int, q.values())
            if j == 30 and (jr, e) == (0, 2):
                assert not any(k % 2 for k in (x, y, z))
                tops[x // 2, y // 2, z // 2] += n
    assert tops == {(7, 4, 4): 1, (6, 5, 4): 1}
    print("outside at 30, right singlet and excess 2", sorted(tops.items()))
    blocked = Counter()
    for i, j, h in permutations(range(3)):
        for k in (i, j):
            w = [4] * 3
            w[k] += 1
            w[i] += 3
            w[h] -= 1
            a, b, c = sorted(w, reverse=True)
            blocked[a, b, c] += 1
            assert not any(
                x >= a and x + y >= a + b and x + y + z == a + b + c for x, y, z in tops
            )
    print("excluded by dominance", sorted(blocked.items()))


def check():
    for group, folder, stem in [
        ("B2=C2", "sp2_window_20261221/level32", "sp2-32"),
        ("A2", "su3_window_20261221/level36", "su3-36"),
        ("A3", "su4_window_20261221/level30", "su4-30"),
    ]:
        path = ALG / folder / "data"
        with gzip.open(path / (stem + ".json.gz")) as f:
            table = json.load(f)
        rows = Counter()
        if group == "B2=C2":
            for line in (path / "cartan.txt").read_text().splitlines():
                t, y, _, r = line.split()
                rows[tuple(ord(x) - 64 for x in t), int(y)] = int(r)
        if group == "A2":
            with gzip.open(path / (stem + "-cartan.jsonl.gz")) as f:
                for x in map(json.loads, f):
                    rows[tuple(x["t"]), x["Y"]] += x["cartan"]
        rows[(), 0] = 1
        tested = Counter()
        size = Counter()
        for item in table:
            t = tuple(item["t"])
            if 2 * sum(t) + sum(t[3:]) > 30:
                continue
            for y, n in enumerate(item["H"]):
                e = sum(t) - y
                assert e >= 0
                if e > 2:
                    continue
                tested[e] += 1
                size[e] += n
                if group != "B2=C2":
                    assert item["stable"][y] == n
                if group != "A3" and e <= 1:
                    assert rows[t, y] == n, (t, y, n, rows[t, y])
        print(
            group,
            "input diagrams at each excess",
            [tested[i] for i in range(3)],
            "classical copies",
            [size[i] for i in range(3)],
        )
        if group == "B2=C2":
            with gzip.open(path / "physical-compact.csv.gz", "rt") as f:
                selected = [
                    r for r in DictReader(f) if int(r["j"]) <= 30 and int(r["2JL"]) <= 2
                ]
            assert all(int(r["outside"]) == 0 for r in selected)
            assert all(
                int(r["survivors"]) == int(r["reduced"]) + int(r["simple"])
                for r in selected
            )
            print(
                group,
                "all marked",
                len(selected),
                "compact rows, gains",
                sum(int(r["simple"]) for r in selected),
            )


def signed():
    # Test both lower products, including all lifts from marked length ten.
    p = ALG / "so7_window_20261221/level30/data/orders.csv"
    with p.open() as f:
        table = list(DictReader(f))
    for name, h, d, marked in [("EDCB", 69, 12, 14), ("FCCB", 77, 18, 20)]:
        (r,) = [v for v in table if v["input"] == name and v["Y"] == "12"]
        assert (int(r["stable"]), int(r["diagonal"]), int(r["common_kernel"])) == (
            h,
            d,
            h - marked,
        )
        assert all(
            int(r[f"{g}_simple"]) == 1 and int(r[f"{g}_leading"]) == marked - 1
            for g in ("SO7", "Sp3")
        )
        print(name, "length twelve", h, d, marked)
        output = ALG / "so7_sp3_mixed_20261223/exact/results" / (name + ".quot")
        head, *data = output.read_text().splitlines()
        mat = fmpq_mat(*map(int, head.split()))
        for line in data:
            i, j, n = line.split()
            if "/" in n:
                mat[int(i), int(j)] = fmpq(*map(int, n.split("/")))
            else:
                mat[int(i), int(j)] = int(n)

        def joint(extra):
            cols = list(range(2, 15)) + extra
            return fmpq_mat([[mat[i, j] for j in cols] for i in range(8)]).rank()

        gains = [joint(u) for u in [[], [0], [1], [0, 1]]]
        assert gains == [6, 7, 7, 7]
        print(name, "lift changes, with B, with C, with both", gains)
    above = set()
    for v in table:
        t = v["input"]
        if int(v["Y"]) != 10 or sum(ord(x) - 64 for x in t) != 12:
            continue
        if int(v["stable"]) - int(v["common_kernel"]) > int(v["diagonal"]):
            above.add(t)
    assert above == {"FCC"}
    print("length ten, excess two, nonzero marked kernel to the Cartan", sorted(above))
    assert all(t[0] > "E" for t in above)


if __name__ == "__main__":
    test_current()
    check()
    signed()
