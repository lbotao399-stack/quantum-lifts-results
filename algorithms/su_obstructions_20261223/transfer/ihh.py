"""Test both signs at IHH and the full denominator at positive length fourteen."""

import argparse
import gzip
import json
import shutil
import sys
from contextlib import redirect_stdout
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from flint import nmod_mat
from ihf import HERE, action, build, pcode, run, sha, shape, tables
from primaries.verify import PREVIOUS, code

if not __debug__:
    raise RuntimeError("enable assertions")


def parents():
    census = json.load(gzip.open(PREVIOUS))
    assert (
        min(
            2 * sum(a["t"])
            for a in census
            if len(a["t"]) <= 3 and a["H"] != a["stable"]
        )
        == 30
    )
    t = shape("IHH")
    last = [range(b, a + 1) for a, b in zip(t, (*t[1:], 0))]
    horizontal = {
        m: sorted(code(u) for u in product(*last) if sum(t) - sum(u) == m)
        for m in (1, 2, 3)
    }
    assert horizontal == {1: ["HHH", "IHG"], 2: ["HHG", "IHF"], 3: ["HHF", "IHE"]}
    print("undotted threshold", 30, "last operations", horizontal)
    strips = {}
    for k in product((0, 1), repeat=3):
        u = tuple(a - b for a, b in zip(t, k))
        if any(k) and tuple(sorted(u, reverse=True)) == u:
            n = sum(k)
            contents = sum(x - i for i, (x, b) in enumerate(zip(t, k), 1) if b)
            strips[code(u)] = n * (sum(t) - 1) - contents - n * (n - 1) // 2
    assert strips == {"HHH": 16, "IHG": 19, "HHG": 34, "IGG": 36, "HGG": 50}
    print("strip scalars", strips)
    return sorted(strips.values())


def table(d):
    old = tables.setup

    def restrict(*args):
        old(*args)
        names = "IHH IIG JHG KGG JIF MFF OEE HGGB HHFB".split()
        rows = sorted(
            set().union(*(tables.c.shapes(shape(s)) for s in names)),
            key=lambda t: (sum(t), t),
        )
        assert len(rows) == 603
        tables.c.diagrams = lambda _: rows

    tables.setup = restrict
    try:
        with redirect_stdout(sys.stderr):
            tables.build("SU3", 50, 251, 1, d / "table")
    finally:
        tables.setup = old
    assert (
        sha(d / "table")
        == "8fc9fa43f9213cc38a70f6b3dc48fbbd1d8d8216039f42c29b77925df0900f0b"
    )
    print("table", sha(d / "table"))
    (d / "frames").mkdir()


def analyse(log):
    scalars = parents()
    f = "total 12509 + rank 52199 + free 9 = 64700 + 17"
    assert f in log and "verified on all 190913 rows" in log
    rows = [
        list(map(int, z.split(":")[1].split()))
        for z in log.splitlines()
        if z.startswith("image ")
    ]
    assert len(rows) == 17 and all(len(r) == 9 for r in rows)
    M = -nmod_mat(rows[:8], 251) * nmod_mat(rows[8:], 251).inv()
    D = nmod_mat([r[:8] for r in M.tolist()], 251)
    p = nmod_mat([[r[-1]] for r in M.tolist()], 251)
    assert D.rank() == 6 and M.rank() == 7
    identity = D**0
    R = identity
    assert [8 - (D - k * identity).rank() for k in [0, *scalars]] == [2, 0, 1, 1, 3, 1]
    for e in scalars:
        R = R * (identity - pow(e, -1, 251) * D)
    assert R.rank() == 2 and not (D * R).rank() and R**2 == R
    a = [int(r[0]) for r in R.tolist()]
    b = [int(r[0]) for r in (R * p).tolist()]
    assert a == [244, 201, 38, 232, 138, 148, 56, 220] and b == [
        130,
        129,
        99,
        167,
        237,
        26,
        21,
        162,
    ]
    assert a[0] * b[1] - a[1] * b[0] == 5346 and 5346 % 251 == 75
    print(f, "verified", 190913)
    print("D", D.tolist())
    print("p", p.transpose().tolist()[0])
    print("ranks", D.rank(), M.rank(), R.rank())
    print("first projected cycle", a, "projected product", b, "minor", 75)


def check_files(d):
    for f, digest in {
        "IHH.seed": "866266edab0a615b774a66fa81d1dcdd0889fcc27b5abf65472d4e53f61aee5d",
        "augmented.bin": "4bd35e375d2bbd22576c73da962d6ad40d2c3d4456f957dfd347271c912777e1",
        "marked.bin": "9529d4d7fabddb1396ef4d2ec31f8701b03851584df3d7f2eddb66b3372f49ea",
        "plus.bin": "f5365db911f8eb8e24f3665866bb4de4018c74e6397f9689f2f822862d374e7c",
    }.items():
        assert sha(d / f) == digest, f
        print(f, digest)


def check(d):
    table(d)
    build(d, ("kernel", "transfer", "words"))
    for t, b, y, i, j, h in [
        ("HHF", 1, 11, 1242, 8189, 0),
        ("IHE", 1, 11, 800, 7109, 0),
        ("IHF", 0, 12, 7429, 39300, 0),
        ("HHG", 0, 12, 5168, 21732, 1),
    ]:
        r = pcode(
            run(d, ["./kernel", "table", t], t + ".log", LAST_Y=y, **action(d, t, b))
        )
        assert r[y - 1][0] == i and r[y] == (j, h), (t, r)
        print(t, b, y, i + j + h, i, j, h)
    cmd = ["./kernel", "table", "IHH"]
    for b, last, expected in [
        (1, 14, [(13102, 0), (52275, 3), (136919, 0)]),
        (0, 15, [(12509, 0), (52191, 0), (138714, 8), (254094, 0)]),
    ]:
        opts = action(d, "IHH", b)
        opts.update(FRAME_MIB=90, STREAM=10500, KEEP=324, SLAB=271)
        r = pcode(run(d, cmd, f"IHH.{b}.split", LAST_Y=last, **opts))
        assert [r[y] for y in range(12, last + 1)] == expected, r
        print("IHH", b, "from 12", expected)
    pivot = d / "piv.IHH.0.14"
    pivot.rename(d / "plain.14")
    try:
        v = run(d, cmd, "source.log", LAST_Y=14, AUGMENT=14, **opts)
    finally:
        (d / "plain.14").rename(pivot)
    assert (
        "total 52191 + rank 138714 + free 8 = 190913 + 0" in v
        and "verified on all 392808 rows" in v
    )
    (d / "solution.bin").rename(d / "IHH.seed")
    raw = (d / "IHH.seed").read_bytes()
    assert raw[:4] == (8).to_bytes(4, "little") and len(raw) == 4 + 190913 * 8
    (d / "first.bin").write_bytes(raw[4:])
    v = run(
        d, ["./transfer", "IHH", "0", "14", "0", "8"], "contract.log", IMAGES=1, **opts
    )
    assert "combined 190913 x 16" in v
    (d / "GGG.cycles").write_bytes(
        gzip.decompress((HERE.parent / "primaries/data/GGG.cycles.gz").read_bytes())
    )
    shutil.copyfile(HERE / "words/IHH14.txt", d / "plan")
    assert (
        sha(d / "plan")
        == "ec177086fcaaf55de7fe76f5a603af835c2dcc6538f82f145e10d23aabc295c3"
    )
    v = run(d, ["./words", "0"], "words.log", **opts)
    assert "closed IHH 392808 x 1" in v
    x = np.fromfile(d / "augmented.bin", np.int8).reshape(190913, 16)
    p = np.fromfile(d / "marked.bin", np.int8).reshape(190913, 1)
    np.column_stack((x, p)).tofile(d / "plus.bin")
    check_files(d)
    pivot = d / "piv.IHH.0.13"
    pivot.rename(d / "plain.13")
    try:
        v = run(
            d,
            cmd,
            "minor.log",
            LAST_Y=13,
            AUGMENT=13,
            COLUMNS=17,
            EXTRA="plus.bin",
            **opts,
        )
    finally:
        (d / "plain.13").rename(pivot)
    analyse(v)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--work", type=Path)
    a = p.parse_args()
    if a.work:
        a.work.mkdir()
        check(a.work.resolve())
    else:
        with TemporaryDirectory() as wd:
            check(Path(wd).resolve())
