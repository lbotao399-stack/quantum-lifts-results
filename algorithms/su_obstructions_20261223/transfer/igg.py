"""Certify both positive lengths at IGG and the products linking two first lifts."""

import argparse
import gzip
import json
import sys
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import nmod_mat
from verify import HERE, PY, build, run, shape, tables
from lineage import pcode
from primaries.verify import PREVIOUS, code, sha

if not __debug__:
    raise RuntimeError("enable assertions")


def source(d):
    old = {code(v["t"]): v for v in json.load(gzip.open(PREVIOUS))}
    for tag, h in (("HED", 2), ("HDD", 1), ("GED", 0), ("HEC", 0)):
        assert old[tag]["opposite"][11] == h
    print("through 36", sha(PREVIOUS))
    base = tables.setup

    def setup(*args):
        base(*args)
        diagrams = sorted(tables.c.shapes(shape("IGG")), key=lambda t: (sum(t), t))
        assert len(diagrams) == 192
        tables.c.diagrams = lambda _: diagrams

    tables.setup = setup
    try:
        with redirect_stdout(sys.stderr):
            tables.build("SU3", 46, 251, 1, d / "table")
    finally:
        tables.setup = base
    digest = sha(d / "table")
    print("table", digest)
    assert digest == "1ab04a40d3efce849ece8afd1177bf0ab83e23342e543baa37e983e4f7928a7f"
    for s in ["GGG", "GGF"]:
        f = HERE.parent / "primaries/data" / (s + ".cycles.gz")
        (d / (s + ".cycles")).write_bytes(gzip.decompress(f.read_bytes()))


def coordinates(v):
    rows = [
        list(map(int, line.split(":")[1].split()))
        for line in v.splitlines()
        if line.startswith("image ")
    ]
    assert len(rows) == 8 and all(len(t) == 5 for t in rows)
    M = nmod_mat(rows, 251)
    assert M.rank() == 4
    q, n = M.transpose().nullspace()
    assert n == 4
    # Pair the eight products with a basis annihilating all relations.
    J = nmod_mat([z[:4] for z in q.tolist()], 251)
    assert not (M.transpose() * J).rank()
    basis = nmod_mat([J.tolist()[i] for i in (0, 1, 2, 4)], 251)
    coords = (J * basis.inv()).tolist()
    expected = [
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 0],
        [0, 0, 0, 1],
        [164, 200, 103, 143],
        [187, 0, 0, 0],
        [0, 187, 0, 96],
    ]
    assert coords == expected
    print("length 14 in basis 0 1 2 4", *coords)
    assert nmod_mat([coords[i] for i in (0, 1, 4, 5)], 251).rank() == 4


def signed(d):
    source(d)
    build(d, ("kernel", "igg"))
    (d / "frames").mkdir()
    opts = dict(
        SU_RUNS=d / "frames",
        THRESH=520,
        FRAME_MIB=115,
        STREAM=11600,
        KEEP=385,
        CHUNK=1984,
        SLAB=290,
    )
    for name, b, r, h, n in [
        ("HFE", 0, 5589, 17448, 49174),
        ("GGF", 1, 2833, 9392, 28129),
    ]:
        log = run(
            d,
            ["./kernel", "table", name],
            name + ".log",
            SIGN_ONLY=b,
            LAST_Y=11,
            AUGMENT=11,
            **opts,
        )
        line = f"total {r} + rank {h} + free 1 = {r + h + 1} + 0"
        assert line in log and f"verified on all {n} rows" in log
        print(name, line)
        (d / "solution.bin").rename(d / (name + ".seed"))
    v = run(d, ["./igg"], "products.log", **opts)
    for line in (
        "closed HFE 11 49174 x 1",
        "closed IFF 13 133330 x 1",
        "closed IGF 13 303759 x 1",
        "closed IGG 13 225569 x 1",
        "closed GGG 12 26648 x 3",
        "closed GGF 12 44319 x 2",
        "closed GGF 11 28129 x 1",
        "closed HGG 14 150418 x 2",
        "closed HGF 12 117388 x 2",
        "closed IGG 14 342983 x 8",
    ):
        assert line in v
        print(line)
    for fn, digest in (
        (
            "append.bin",
            "4871fc58e93a7713501cdb082c079a107c7ecc6dfad1c379059e50458ba87b8b",
        ),
        ("igs.bin", "a4c2b7f1e3994a0c6722ca65a7fbe58f6421b56be0045702b75798b5abb0aca0"),
    ):
        assert sha(d / fn) == digest
        print(fn, digest)
    run(
        d,
        [*PY, HERE / "dimensions.py", "table", "IGG", "0", "5", "16", "sizes"],
        "layout",
    )
    opts.update(SIZES=d / "sizes", SIGN_ONLY=0)
    cmd = ["./kernel", "table", "IGG"]
    log = run(d, cmd, "split.log", LAST_Y=15, **opts)
    ranks = pcode(log)
    assert ranks == {
        **{j: (0, 0) for j in range(9)},
        9: (12, 0),
        10: (696, 0),
        11: (5850, 0),
        12: (26905, 0),
        13: (77906, 1),
        14: (147659, 4),
        15: (195324, 0),
    }
    print("IGG", sorted(ranks.items()))
    for y, n, file, expected, checked in [
        (12, 1, "append.bin", "total 5850 + rank 26906 + free 0 = 32755 + 1", 104812),
        (13, 8, "igs.bin", "total 26905 + rank 77910 + free 5 = 104812 + 8", 225569),
    ]:
        pivot = d / f"piv.IGG.0.{y}"
        backup = d / f"plain.{y}"
        pivot.rename(backup)
        v = run(
            d, cmd, f"append.{y}", LAST_Y=y, AUGMENT=y, COLUMNS=n, EXTRA=file, **opts
        )
        backup.rename(pivot)
        assert expected in v and f"verified on all {checked} rows" in v
        print(expected)
        if y == 13:
            coordinates(v)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", type=Path, help="save the replay in a new directory")
    args = parser.parse_args()
    if args.work:
        args.work.mkdir()
        signed(args.work.resolve())
    else:
        with TemporaryDirectory() as tmp:
            signed(Path(tmp).resolve())


if __name__ == "__main__":
    main()
