"""Products and the Taylor lowering on the six positive SU(3) adjoints at 48."""

import argparse
import gzip
import shutil
import json
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import nmod_mat

from ihf import HERE, action, build, cartan, pcode, run, sha, table, shape
from primaries.verify import PREVIOUS, code

if not __debug__:
    raise RuntimeError("enable assertions")


def positive_inputs(d):
    for tag in ("GGF", "GGG"):
        path = HERE.parent / "primaries/data" / (tag + ".cycles.gz")
        (d / (tag + ".cycles")).write_bytes(gzip.decompress(path.read_bytes()))
    shutil.copyfile(HERE / "words/IHG14.txt", d / "plan")
    assert (
        sha(d / "plan")
        == "d7e8cf3f772537299f548f1a16c1e2d4d65352bb08e50647bfb770b6abfd65e9"
    )


def strips():
    old = json.load(gzip.open(PREVIOUS))
    assert (
        min(2 * sum(a["t"]) for a in old if len(a["t"]) <= 3 and a["H"] != a["stable"])
        == 30
    )
    t = shape("IHG")
    steps = [range(b, a + 1) for a, b in zip(t, (*t[1:], 0))]
    assert [
        [code(u) for u in product(*steps) if sum(t) - sum(u) == n] for n in (1, 2, 3)
    ] == [
        ["HHG", "IGG", "IHF"],
        ["HGG", "HHF", "IGF", "IHE"],
        ["HGF", "HHE", "IGE", "IHD"],
    ]
    eigen = []
    for k in product((0, 1), repeat=3):
        n = sum(k)
        if not n:
            continue
        contents = sum(v - i for i, (v, b) in enumerate(zip(t, k), 1) if b)
        eigen.append(n * (sum(t) - 1) - contents - n * (n - 1) // 2)
    assert sorted(eigen) == [15, 17, 19, 31, 33, 35, 48]
    return eigen


def parents(d):
    cartan(d, [("IGF", 12, 2), ("IHE", 12, 2), ("IGE", 11, 1)])
    for tag, sign, y, i, j, n in [
        ("HHF", 0, 12, 7828, 28963, 0),
        ("IGF", 0, 12, 11789, 47446, 2),
        ("IHE", 0, 12, 7074, 32877, 2),
        ("HGF", 1, 11, 3148, 15147, 0),
        ("HHE", 1, 11, 1369, 7982, 0),
        ("IGE", 1, 11, 1953, 12983, 1),
        ("IHD", 1, 11, 553, 4480, 0),
    ]:
        ranks = pcode(
            run(
                d,
                ["./kernel", "table", tag],
                tag + ".ranks",
                SU_RUNS=d / "frames",
                THRESH=520,
                SIGN_ONLY=sign,
                LAST_Y=y,
            )
        )
        assert ranks[y - 1][0] == i and ranks[y] == (j, n)
        print(tag, sign, y, i + j + n, i, j, n)


def basis(log):
    line = "total 30306 + rank 106724 + free 6 = 137024 + 12"
    assert line in log and "verified on all 350588 rows" in log
    print(line, "verified", 350588)
    rows = [
        list(map(int, line.split(":")[1].split()))
        for line in log.splitlines()
        if line.startswith("image ")
    ]
    assert len(rows) == 12 and all(len(row) == 6 for row in rows)
    D = -nmod_mat(rows[:6], 251) * nmod_mat(rows[6:], 251).inv()
    assert D.tolist() == [
        [31, 242, 0, 206, 153, 124],
        [0, 15, 0, 0, 0, 151],
        [0, 0, 17, 0, 0, 165],
        [0, 0, 0, 17, 0, 150],
        [0, 0, 0, 0, 17, 244],
        [0, 0, 0, 0, 0, 0],
    ]
    k = [-15, -77, -54, 65, 89, 1]
    assert D.rank() == 5 and not (D * nmod_mat([k], 251).transpose()).rank()
    identity = nmod_mat([[int(i == j) for i in range(6)] for j in range(6)], 251)
    assert [(D - e * identity).rank() for e in (0, 15, 17, 31)] == [5, 5, 3, 5]
    R = identity
    for e in strips():
        R = R * (identity - pow(e, -1, 251) * D)
    assert R**2 == R and R.rank() == 1 and not (D * R).rank()
    assert [int(r[-1]) for r in R.tolist()] == [a % 251 for a in k]
    print("D", D.tolist())
    print("eigenvalues", 0, 15, 17, 17, 17, 31, "lowest", k)


def check(d):
    table(d)
    build(d, ("kernel", "words", "transfer"))
    parents(d)
    positive_inputs(d)
    opts = action(d, "IHG", 0)
    cmd = ["./kernel", "table", "IHG"]
    r = pcode(run(d, cmd, "IHG.log", LAST_Y=14, **opts))
    assert [r[y] for y in (12, 13, 14)] == [(30306, 0), (106718, 0), (243864, 6)]
    print("IHG", 0, 14, 350588, 106718, 243864, 6)
    opts.update(FRAME_MIB=108, STREAM=10900, KEEP=325, SLAB=280)
    v = run(d, ["./words", "0"], "six.log", **opts)
    assert "closed IHG 635039 x 6" in v
    (d / "marked.bin").rename(d / "first.bin")
    assert (
        sha(d / "first.bin")
        == "a590f34e23cde58338cb397143f589408b67adeda4c47e4818ec90b7fb123030"
    )
    print("six products", sha(d / "first.bin"), "closed on", 635039)
    v = run(
        d,
        ["./transfer", "IHG", "0", "14", "0", "6"],
        "contraction.log",
        IMAGES=1,
        **opts,
    )
    assert "combined 350588 x 12" in v
    assert (
        sha(d / "augmented.bin")
        == "522155c55083f5e0dbe0344f5e88a74cc55a44b9c7f60a98a55f7e334c098996"
    )
    print("products and contractions", sha(d / "augmented.bin"))
    pivot = d / "piv.IHG.0.13"
    pivot.rename(d / "plain.13")
    try:
        log = run(
            d,
            cmd,
            "minor.log",
            LAST_Y=13,
            AUGMENT=13,
            COLUMNS=12,
            EXTRA="augmented.bin",
            **opts,
        )
    finally:
        (d / "plain.13").rename(pivot)
    basis(log)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", type=Path)
    args = parser.parse_args()
    if args.work:
        args.work.mkdir()
        check(args.work.resolve())
    else:
        with TemporaryDirectory() as tmp:
            check(Path(tmp).resolve())
