"""Complete rank-three neighbours and the two translated relation spaces."""

from paths_local import ALG, FOUR, SEVEN
from collections import defaultdict, Counter
import csv, gzip, json, os, subprocess, sys
from pathlib import Path
from tempfile import TemporaryDirectory
from ranks import images, weyl
import skew
from products import scan
import terminal
from flint import fmpq_mat

sys.path.insert(0, str(SEVEN))
from audit import weights

W = tuple((s, s, 6 - s, 3 - s, 3 - s) for s in range(4)) + (
    (0, 0, 6, 3, 2),
    (1, 1, 5, 2, 1),
)
# Dimensions of the ideal, split ranks, joint ranks. Terminal entries test the symbol alone.
table = (
    ((16, 16, 0), (119, 103, 0), (263, 150, 160), (191, 41, 0), (41, 0, 0)),
    ((157, 156, 157), (466, 310, 0), (495, 149, 184), (149, 0, 0)),
    ((97, 90, 97), (142, 52, 0), (55, 0, 3)),
    ((4, 1, 4), (1, 0, 0)),
    ((16, 16, 0), (58, 42, 0), (75, 25, 33), (25, 0, 0)),
    ((64, 58, 64), (102, 44, 0), (52, 0, 8)),
)


def test():
    data = {(s, i): a for s, r in enumerate(table) for i, a in enumerate(r, 8)}
    with TemporaryDirectory() as tmp:
        d = Path(tmp)
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                FOUR / "tape.cpp",
                "-o",
                d / "tape",
            ],
            check=True,
        )
        for (s, y), (m, k, h) in data.items():
            w = W[s]
            assert m == skew.dimension("C", 3, y - 6, w[2:] + w[:2])
            prev = data.get((s, y - 1), (0, 0, 0))[1]
            dim = m - prev - k
            if h:
                assert h - k == dim - int((s, y) == (1, 10))
            else:
                assert dim == 0
            if k or h:
                images(d, s, y, 17, h if not k else None, rank=3, weights=W, table=data)
    for s, e, r in [
        (0, 2, (30, 20)),
        (1, 1, (68, 33)),
        (2, 2, (136, 129)),
        (3, 1, (9, 6)),
        (4, 1, (17, 9)),
    ]:
        scan(W[s], e, r, rank=3)


def check():
    t = {tuple(a["t"]): a for a in json.load(gzip.open(SEVEN / "data/so7.json.gz"))}
    pull = defaultdict(list)
    for w in W:
        for q, n in weyl(w).items():
            pull[q].append((w, n))
    keys = {
        "stable": "stable_H",
        "H": "classical",
        "stable_image": "stable_image",
        "finite": "finite_cochains",
        "relations": "finite_identities",
        "cover_out": "stable_Q0_out",
        "Q0_out": "Q0_out",
    }
    stated = defaultdict(Counter)
    with gzip.open(SEVEN / "data/so7.csv.gz", "rt") as f:
        obj = csv.reader(f)
        head = next(obj)
        for a in obj:
            for w, n in pull.get(tuple(map(int, a[1:6])), []):
                stated[w, int(a[6])].update(
                    {k: n * int(v) for k, v in zip(head[8:], a[8:], strict=True)}
                )
    result = Counter()
    for s, w in enumerate(W):
        parts = {}
        for l in t:
            if sum(w) != sum(l):
                continue
            m = sum(n * weights(l).get(q[2:] + q[:2], 0) for q, n in weyl(w).items())
            assert m >= 0
            if m:
                parts[l] = m
        for y in range(sum(w) + 1):
            q = stated[w, y]
            for k, label in keys.items():
                assert q[label] == sum(t[u][k][y] * n for u, n in parts.items())
            if q["classical"] > q["stable_image"]:
                seq = [
                    (l, h)
                    for l, h in parts.items()
                    if t[l]["H"][y] > t[l]["stable_image"][y]
                ]
                print("outside SO products", w, y, seq)
        if s >= 4:
            continue
        outputs = []
        for spin in (3, 2, 1):
            y = sum(w) - spin
            q = stated[w, y]

            def ideal(l):
                row = [z[1] for z in table[s]]
                if l < 8 or l >= 8 + len(row):
                    return 0
                return table[s][l - 8][0] - row[l - 8] - (row[l - 9] if l > 8 else 0)

            sp = q["stable_H"] - ideal(y) + int((s, y) == (1, 10))
            # At odd length 9 the connecting map accounts for the extra copy.
            h = sp + int((s, y) == (1, 9))
            vals = q["classical"], q["stable_image"], h, sp
            assert q["finite_identities"] == (
                skew.dimension("B", 3, y - 6, w[2:] + w[:2]) if y >= 8 else 0
            )
            for i, v in enumerate(vals):
                result[spin, i] += v
            outputs.append(vals)
        print("SO, stable, Sp, stable", w, outputs)
    assert [tuple(result[spin, k] for k in range(4)) for spin in (3, 2, 1)] == [
        (165, 165, 165, 165),
        (151, 150, 150, 149),
        (40, 40, 39, 39),
    ]
    assert stated[W[4], 10]["stable_image"] == 9
    assert (t[(4, 2, 2, 2)]["stable"][10], t[(4, 2, 2, 2)]["stable_image"][10]) == (
        2,
        0,
    )
    # The orthogonal pencil has two independent identity columns in this type.
    cols = [
        terminal.build(1, False),
        terminal.build(1, True),
        terminal.quadratic(terminal.build(0, True)),
    ]
    out = []
    for shape in [(2,) * 5, (4, 2, 2, 2)]:
        f = terminal.functionals(shape)
        out.append([str(sum(f.get(w, 0) * n for w, n in v.items())) for v in cols])
    A = fmpq_mat([z[:2] for z in out])
    assert A.det()
    print(
        "quadratic product tests",
        out,
        "det",
        A.det(),
        "coordinates",
        list(map(str, A.solve(fmpq_mat([[z[2]] for z in out])).entries())),
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    check()
    test()
