"""Verify the fifteen-dimensional SU(3) flavour multiplet and its page tests."""

import argparse
import gzip
import json
import re
import sys
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import nmod_mat

from verify import HERE, PY, build, run, shape, table, tables
from lineage import PREVIOUS, cartan, code, pcode

if not __debug__:
    raise RuntimeError("enable assertions")


def census():
    db = {code(v["t"]): v for v in json.load(gzip.open(PREVIOUS))}
    for y, entries in (
        (
            12,
            {
                "HEE": 1,
                "IED": 2,
                "HDDA": 1,
                "GDDB": 1,
                "GDDA": 0,
                "HDCA": 0,
                "HDD": 0,
                "FDDB": 0,
                "GDCB": 0,
            },
        ),
        (10, {"GDD": 1, "GEE": 1, "HED": 1, "IEC": 0, "FDD": 0, "GDC": 0}),
        (9, {"FEE": 0, "GED": 0, "HEC": 0, "IEB": 0}),
    ):
        for key, h in entries.items():
            assert db[key]["opposite"][y] == h
    for tag, y, n in (("HEE", 12, 1), ("IED", 12, 2)):
        assert db[tag]["proper_by_sign"][y][1] == n
    for tag, rank in (("HDDA", 30982), ("GDDB", 93252)):
        assert db[tag]["rank_by_sign"][11][1] == rank
    print("through 36", sha256(PREVIOUS.read_bytes()).hexdigest())


def images(log, n, k):
    rows = [
        list(map(int, line.split(":")[1].split()))
        for line in log.splitlines()
        if line.startswith("image ")
    ]
    assert len(rows) == n and all(len(t) == k for t in rows)
    return rows


def check(d):
    opts = dict(
        SIGN_ONLY=1,
        FRAME_MIB=110,
        THRESH=515,
        KEEP=300,
        STREAM=8300,
        CHUNK=1216,
        SLAB=233,
        SU_RUNS=d / "frames",
    )
    (d / "frames").mkdir()

    def split(tag, y, path, **kw):
        return run(d, ["./kernel", "table", tag], path, LAST_Y=y, **opts, **kw)

    def seed(tag, y, r, h, n, m, **kw):
        v = split(tag, y, tag + ".seed.log", AUGMENT=y, **kw)
        assert f"total {r} + rank {h} + free {n} = {r + h + n} + 0" in v
        assert f"verified on all {m} rows" in v
        (d / "solution.bin").rename(d / (tag + ".seed"))
        print(tag, y, r, h, n, m)

    def augmented(tag, y, name, cols, r, h, k, m, **kw):
        path = d / f"piv.{tag}.1.{y}"
        copy = path.with_suffix(".plain" + str(y))
        path.rename(copy)
        try:
            v = split(tag, y, tag + ".aug", AUGMENT=y, EXTRA=name, COLUMNS=cols, **kw)
        finally:
            copy.replace(path)
        summary = f"total {r} + rank {h} + free {k} = {r + h + k - cols} + {cols}"
        assert summary in v and f"verified on all {m} rows" in v
        print(tag, summary, "verified", m)
        return images(v, cols, k)

    for tag, y, r, h, n, m in (
        ("GEE", 10, 1407, 4079, 1, 10194),
        ("HED", 10, 1206, 4490, 1, 13258),
        ("HEE", 12, 8520, 12391, 1, 23894),
        ("IED", 12, 7905, 14369, 2, 29972),
        ("IEE", 12, 7204, 16123, 5, 37057),
    ):
        seed(tag, y, r, h, n, m)
    v = split("IEE", 13, "IEE.log")
    assert pcode(v)[13] == (20932, 2)
    assert re.search(r"^restored 11 7204 5$", v, re.M)
    fixed = gzip.decompress((HERE / "IEE.cycle.gz").read_bytes())
    assert len(fixed) == 23332
    (d / "IEE.cycle").write_bytes(fixed)
    v = run(d, ["./ancestor"], "first.log", **opts)
    assert "closed IEE 12 37057 x 6" in v and "closed HDDB 12 294396 x 5" in v
    for name in ("IEE.seed", "proper.bin", "first.bin"):
        print(name, sha256((d / name).read_bytes()).hexdigest())
    residues = (d / "IEE.seed").read_bytes()
    assert len(residues) == 4 + 23332 * 5
    assert (d / "proper.bin").read_bytes()[5::6] == fixed
    R = augmented("IEE", 11, "proper.bin", 6, 1649, 7209, 6, 23332)

    def rank(a):
        return nmod_mat(a, 251).rank() if a else 0

    dims = [j - rank(R) + rank(R[j:]) for j in range(1, 7)]
    assert rank(R) == 1 and dims == [1, 2, 3, 4, 4, 5]
    print("IEE successive ranks", dims)
    settings = {}
    for tag, y in (("HDDB", 12), ("GCCBB", 11)):
        layout = d / (tag + ".sizes")
        run(
            d,
            [*PY, HERE / "dimensions.py", "table", tag, "1", "5", str(y + 1), layout],
            tag + ".layout",
        )
        settings[tag] = dict(SIZES=layout)
    seed("HDDB", 12, 138073, 168290, 3, 294396, **settings["HDDB"])
    R = augmented(
        "HDDB", 11, "first.bin", 5, 65016, 138073, 301, 306366, **settings["HDDB"]
    )
    assert rank(R) == 5
    print("all five first images are boundaries modulo 251")
    v = run(d, ["./lower"], "control", **opts)
    assert "commuted 1315294" in v
    print(v.strip())
    rows = []
    for tag, cores, h, k, r, low, m in (
        (
            "HDDA",
            ["GDDA", "HDCA"],
            30982,
            88,
            17664,
            62869,
            51538,
        ),
        (
            "GDDB",
            ["GDCB", "GDDA"],
            93252,
            175,
            70405,
            168402,
            112380,
        ),
    ):
        assert pcode(split(tag, 11, tag + ".log"))[11] == (h, k)
        v = run(
            d, ["./lower", "HDDB", tag, "1", "12", "3", *cores], tag + ".flow", **opts
        )
        assert f"closed {tag} {low} by 6 -> {m}" in v
        R = augmented(tag, 11, tag + ".bin", 6, r, h + 1, k + 5, low)
        a, dimension = nmod_mat(R, 251).transpose().nullspace()
        x = [z[0] for z in a.tolist()]
        assert dimension == 1
        rows.extend([x[:3], x[3:]])
        print(tag, *cores, x)
    assert rank(rows[:2]) == 2 and rank(rows) == 3
    print("two HDDA components independent, joint rank with GDDB", rank(rows))
    v = split("GCCBB", 11, "GCCBB.log", **settings["GCCBB"])
    assert pcode(v)[10][0] == 179694 and pcode(v)[11] == (200534, 624)
    print(v.splitlines()[-1])

    saved = tables.setup

    def smaller(*args):
        saved(*args)
        allrows = sorted(tables.c.shapes(shape("FBBBBB")), key=lambda u: (sum(u), u))
        tables.c.diagrams = lambda _: allrows

    tables.setup = smaller
    try:
        with redirect_stdout(sys.stderr):
            tables.build("SU3", 38, 251, 1, d / "short")
    finally:
        tables.setup = saved
    v = run(d, ["./kernel", "short", "FBBBBB"], "third.log", LAST_Y=10, **opts)
    assert pcode(v)[9][0] == 35481 and pcode(v)[10] == (36118, 0)
    print(v.splitlines()[-1])
    print("one generator in five copies, all three page tests passed")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", type=Path, help="keep the logs in a new directory")
    args = ap.parse_args()

    def compute(d):
        census()
        cartan(
            d, (("IEE", 11, 5), ("IEE", 13, 2), ("HDDB", 11, 296), ("GCCBB", 11, 624))
        )
        table(d)
        check(build(d, ("kernel", "ancestor", "lower")))

    if args.work:
        args.work.mkdir()
        compute(args.work.resolve())
    else:
        with TemporaryDirectory() as root:
            compute(Path(root).resolve())


if __name__ == "__main__":
    main()
