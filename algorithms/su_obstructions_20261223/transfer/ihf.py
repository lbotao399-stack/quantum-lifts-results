"""Two proper product directions in the negative IHF top of SU(3)."""

import argparse
import shutil
import sys
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import nmod_mat

from verify import HERE, PY, build, run, shape, tables
from lineage import cartan, census, pcode
from primaries.verify import sha

if not __debug__:
    raise RuntimeError("enable assertions")


def table(d):
    original = tables.setup

    def restricted(*args):
        original(*args)
        top = ["IHF", "IHG", "HHH", "JGG"]
        diagrams = sorted(
            set().union(*(tables.c.shapes(shape(s)) for s in top)),
            key=lambda t: (sum(t), t),
        )
        assert len(diagrams) == 245
        tables.c.diagrams = lambda _: diagrams

    tables.setup = restricted
    try:
        with redirect_stdout(sys.stderr):
            tables.build("SU3", 48, 251, 1, d / "table")
    finally:
        tables.setup = original
    assert (
        sha(d / "table")
        == "1d347b4cf1cbd1cbf81d7df4f8ee4ab6994b46da728b981d0087a47b2bda2653"
    )
    print("table", sha(d / "table"))
    (d / "frames").mkdir()


def seed(d, options):
    for tag, b, y, r, h, key in [
        (
            "GDD",
            1,
            10,
            1822,
            1,
            "5146f3469904efaa2a38cbb82923a7bef26b00ed21d548d268b171fa4333343e",
        ),
        (
            "HEE",
            0,
            11,
            8977,
            2,
            "faf91440ebbc531c924841d956d3b152a38632be5dfd78bc475ed4ebe1c90893",
        ),
    ]:
        v = run(
            d,
            ["./kernel", "table", tag],
            tag + ".log",
            SIGN_ONLY=b,
            LAST_Y=y,
            AUGMENT=y,
            **options,
        )
        assert f"+ rank {r} + free {h} =" in v and "verified on all" in v
        path = d / (tag + ".seed")
        (d / "solution.bin").rename(path)
        assert sha(path) == key
        print(tag, y, r, h, key)


def action(d, tag, sign):
    key = d / f"{tag}.{sign}.keys"
    run(
        d,
        [*PY, HERE / "dimensions.py", "table", tag, str(sign), "5", "16", key],
        tag + ".sizes",
    )
    return dict(
        SU_RUNS=d / "frames",
        SIZES=key,
        THRESH=520,
        FRAME_MIB=104,
        STREAM=11700,
        KEEP=375,
        CHUNK=1984,
        SLAB=295,
        SIGN_ONLY=sign,
    )


def check(d):
    census()
    cartan(d, [("IHF", 13, 4)])
    table(d)
    build(d, ("kernel", "words"))
    seed(d, dict(SU_RUNS=d / "frames", THRESH=520))
    opts = action(d, "IHF", 1)
    cmd = ["./kernel", "table", "IHF"]
    r = pcode(run(d, cmd, "IHF.log", LAST_Y=14, **opts))
    assert [r[y] for y in range(11, 15)] == [
        (7561, 0),
        (38812, 0),
        (119902, 5),
        (241502, 2),
    ]
    for y in [12, 13, 14]:
        print("IHF", y, r[y - 1][0], *r[y])
    opts.update(FRAME_MIB=82, STREAM=10800, KEEP=325, SLAB=280)
    shutil.copyfile(HERE / "words/IHF14.txt", d / "plan")
    v = run(d, ["./words", "1"], "words.log", **opts)
    assert "closed IHF 580666 x 3" in v
    assert (
        sha(d / "marked.bin")
        == "b8d20c5daceed010d6fb4ea80640e56a09e6b0b7d1bae3204685037131e27b67"
    )
    print("closed 580666 x 3", sha(d / "marked.bin"))
    pivot = d / "piv.IHF.1.13"
    pivot.rename(d / "plain.13")
    v = run(
        d,
        cmd,
        "minor.log",
        LAST_Y=13,
        AUGMENT=13,
        COLUMNS=3,
        EXTRA="marked.bin",
        **opts,
    )
    (d / "plain.13").rename(pivot)
    line = "total 38812 + rank 119904 + free 6 = 158719 + 3"
    assert line in v and "verified on all 361406 rows" in v
    print(line, "verified", 361406)
    projection = [
        list(map(int, s.split(":")[1].split()))
        for s in v.splitlines()
        if s.startswith("image ")
    ]
    assert len(projection) == 3 and all(len(row) == 6 for row in projection)
    m = nmod_mat(projection, 251)
    assert (
        m.rank() == 1
        and not any(projection[0])
        and any(projection[1])
        and any(projection[2])
    )
    assert not (nmod_mat([[1, 0, 0], [0, 1, 28]], 251) * m).rank()
    print("kernel projection", projection)
    print("independent columns 0 and 1, column 2 = 28 times 1 mod 251")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--work", type=Path)
    a = p.parse_args()
    if a.work:
        a.work.mkdir()
        check(a.work.resolve())
    else:
        with TemporaryDirectory() as tmp:
            check(Path(tmp).resolve())
