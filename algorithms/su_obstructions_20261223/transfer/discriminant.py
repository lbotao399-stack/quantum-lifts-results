"""Compare the two degree-six scalar multiplications on all of negative IEE."""

import argparse
from contextlib import redirect_stdout
import gzip
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

from flint import nmod_mat
import numpy as np

from fifteen import images
from ihf import HERE, PY, build, cartan, pcode, run, sha, shape, tables

if not __debug__:
    raise RuntimeError("enable assertions")


def setup(d):
    init = tables.setup

    def diagrams(*args):
        init(*args)
        tags = ["OEE", "HDDB"]
        pieces = set().union(*(tables.c.shapes(shape(t)) for t in tags))
        tables.c.diagrams = lambda _: sorted(pieces, key=lambda u: (sum(u), u))

    tables.setup = diagrams
    try:
        with redirect_stdout(sys.stderr):
            tables.build("SU3", 50, 251, 1, d / "table")
    finally:
        tables.setup = init
    assert (
        sha(d / "table")
        == "2ea2d54d4277b416997dadf962ff2a67dc9b99bbc934d1af7aeb6012fa256ad6"
    )
    print("table", sha(d / "table"))
    (d / "frames").mkdir()
    build(d, ("kernel", "words", "ancestor"))
    keys = set()
    for t, y in (("IEE", 12), ("KEE", 14), ("LEE", 15), ("MEE", 16), ("OEE", 19)):
        k = d / (t + ".keys")
        run(
            d,
            [
                *PY,
                HERE / "dimensions.py",
                "table",
                t,
                str(1 - y % 2 if t != "OEE" else 1),
                "0",
                str(y + 1),
                k,
            ],
            t + ".layout",
        )
        keys.update(k.read_text().splitlines())
    (d / "keys").write_text("".join(s + "\n" for s in sorted(keys)))


def options(d):
    return dict(
        SU_RUNS=d / "frames",
        SIZES=d / "keys",
        THRESH=480,
        FRAME_MIB=92,
        STREAM=11700,
        KEEP=264,
        CHUNK=1736,
        SLAB=230,
        SIGN_ONLY=1,
    )


def signed(d):
    log = run(d, ["./kernel", "table", "OEE"], "OEE.split", LAST_Y=19, **options(d))
    v = pcode(log)
    for y, values in enumerate(
        ((0, 0), (2593, 11), (14795, 0), (46108, 47), (82717, 6), (93973, 4)), 14
    ):
        assert v[y] == values, (y, v[y])
        print("OEE", y, sum(v[y]) + v[y - 1][0], v[y - 1][0], *values)
    cartan(d, (("OEE", 15, 11), ("OEE", 17, 47), ("OEE", 19, 4)))


def augmented(d, tag, y, opt, extra, n, i, j, k, m):
    pivot = d / f"piv.{tag}.1.{y}"
    keep = pivot.with_suffix(".plain" + str(y))
    pivot.rename(keep)
    try:
        v = run(
            d,
            ["./kernel", "table", tag],
            tag + ".aug",
            LAST_Y=y,
            AUGMENT=y,
            EXTRA=extra,
            COLUMNS=n,
            **opt,
        )
    finally:
        keep.rename(pivot)
    total = f"total {i} + rank {j} + free {k} = {i + j + k - n} + {n}"
    assert total in v and f"verified on all {m} rows" in v
    a = nmod_mat(images(v, n, k), 251)
    print(tag, total, "verified", m, "projected rank", a.rank())
    return a


def seeds(d):
    opt = dict(
        SIGN_ONLY=1,
        FRAME_MIB=110,
        THRESH=515,
        KEEP=300,
        STREAM=8300,
        CHUNK=1216,
        SLAB=233,
        SU_RUNS=d / "frames",
    )
    for t, y, i, j, h, m in (
        ("GEE", 10, 1407, 4079, 1, 10194),
        ("HED", 10, 1206, 4490, 1, 13258),
        ("HEE", 12, 8520, 12391, 1, 23894),
        ("IED", 12, 7905, 14369, 2, 29972),
        ("IEE", 12, 7204, 16123, 5, 37057),
    ):
        v = run(d, ["./kernel", "table", t], t + ".log", LAST_Y=y, AUGMENT=y, **opt)
        assert f"total {i} + rank {j} + free {h} = {i + j + h} + 0" in v
        assert f"verified on all {m} rows" in v
        (d / "solution.bin").rename(d / (t + ".seed"))
    fixed = gzip.decompress((HERE / "IEE.cycle.gz").read_bytes())
    (d / "IEE.cycle").write_bytes(fixed)
    v = run(d, ["./ancestor", "--products"], "ancestor.log", **opt)
    assert "closed IEE 12 37057 x 6" in v
    for name, key in [
        (
            "IEE.seed",
            "9c3da14be6b584cdd8d68ddcd2598d4523760883a56dbf576b2a9c21d2d78bca",
        ),
        (
            "proper.bin",
            "a304da2b9726eda77be2be11b4f334690b7917351df01a7f8685d26d918e1b68",
        ),
    ]:
        assert sha(d / name) == key
        print(name, key)
    a = np.fromfile(d / "IEE.seed", np.int8)[4:].reshape(23332, 5)
    b = np.fromfile(d / "proper.bin", np.int8).reshape(23332, 6)
    assert b[:, 5].tobytes() == fixed
    np.hstack([a, b]).tofile(d / "joint.bin")
    v = augmented(d, "IEE", 11, opt, "joint.bin", 11, 1649, 7209, 11, 23332)
    w = v.tolist()
    top = nmod_mat(w[:5], 251)
    bottom = nmod_mat(w[5:], 251)
    assert bottom.rank() == v.rank() == 6
    z = v.transpose().rref()[0].tolist()[:6]
    left = nmod_mat([r[:5] for r in z], 251)
    right = nmod_mat([r[5:] for r in z], 251)
    coordinates = -(right.inv() * left).transpose()
    assert coordinates * bottom + top == nmod_mat(5, 11, 251)
    assert coordinates.rank() == 5
    assert nmod_mat([r[:5] for r in coordinates.tolist()], 251).rank() == 4
    return coordinates


def products(d):
    shutil.copyfile(HERE / "words/OEE18.txt", d / "plan")
    opts = options(d)
    s = run(d, ["./words", "1"], "products.log", **opts)
    for item in (
        "closed IEE 37057 x 5",
        "5 of 5 OEE 18 128831 x 10",
        "closed OEE 176694 x 10",
    ):
        assert item in s
        print(item)
    rel = augmented(d, "OEE", 17, opts, "marked.bin", 10, 14795, 46114, 51, 128831)
    assert rel.rank() == 4
    return rel


def compare(coordinates, rel):
    r = rel.transpose().rref()[0].tolist()[:4]
    b = nmod_mat([v[:5] for v in r], 251)
    c = nmod_mat([v[5:] for v in r], 251)
    assert b.rank() == c.rank() == 4 and c == 209 * b
    assert b.tolist() == [
        [1, 0, 0, 0, 0],
        [0, 1, 0, 0, 121],
        [0, 0, 1, 0, 168],
        [0, 0, 0, 1, 134],
    ]
    print("left", b.tolist(), "right multiplier", 209)
    line = nmod_mat([[0, 130, 83, 117, 1]], 251)
    assert line * b.transpose() == line * c.transpose() == nmod_mat(1, 4, 251)
    on_basis = line * coordinates
    assert on_basis.tolist() == [[0, 104, 0, 137, 237, 170]]
    print("functional", line.tolist()[0], "on marked columns", on_basis.tolist()[0])
    # Test each pair also by adding unit-family columns to the relation subspace.
    for i, expected in enumerate((1, 2, 1, 2, 2, 2)):
        v = [row[i] for row in coordinates.tolist()]
        added = nmod_mat(r + [v + [0] * 5, [0] * 5 + v], 251)
        assert added.rank() == 4 + expected
    print("pair ranks modulo 251", 1, 2, 1, 2, 2, 2)


def check(d):
    setup(d)
    signed(d)
    compare(seeds(d), products(d))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path)
    arg = parser.parse_args()
    if arg.work:
        arg.work.mkdir()
        check(arg.work.resolve())
    else:
        with TemporaryDirectory() as root:
            check(Path(root).resolve())
