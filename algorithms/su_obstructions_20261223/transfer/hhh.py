"""Isolate the lowest negative SU(3) singlet at level 48."""

import argparse
import gzip
import json
import struct
import sys
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import nmod_mat

from verify import HERE, PY, build, run, shape, tables
from primaries.verify import PREVIOUS, code, sha
from lineage import pcode

if not __debug__:
    raise RuntimeError("enable assertions")


def setup(d):
    short = []
    for a in json.load(gzip.open(PREVIOUS)):
        t = a["t"]
        if 2 * sum(t) + sum(t[3:]) <= 24:
            for i, (total, stable) in enumerate(zip(a["H"], a["stable"])):
                if total != stable:
                    short.append((code(t), i, total - stable))
    assert short == [("BBBBB", 7, 1)]
    print("outside stable through 24", short)
    original = tables.setup

    def restrict(*args):
        original(*args)
        diagrams = sorted(
            set(tables.c.shapes(shape("HHH"))) | set(tables.c.shapes(shape("GGGB"))),
            key=lambda t: (sum(t), t),
        )
        assert len(diagrams) == 305
        tables.c.diagrams = lambda _: diagrams

    tables.setup = restrict
    try:
        with redirect_stdout(sys.stderr):
            tables.build("SU3", 48, 251, 1, d / "table")
    finally:
        tables.setup = original
    assert (
        sha(d / "table")
        == "39666f13b3dfac69bce0fc5f5e7cfe1f7e60fcb5105f3a08b033420e6c1d8251"
    )
    print("signed table", sha(d / "table"))
    (d / "frames").mkdir()


def options(d):
    return dict(
        SU_RUNS=d / "frames",
        THRESH=520,
        FRAME_MIB=112,
        STREAM=11750,
        KEEP=424,
        CHUNK=1952,
        SLAB=320,
        SIGN_ONLY=1,
    )


def sizes(d, tag, sign, y):
    file = d / f"{tag}.keys"
    run(
        d,
        [*PY, HERE / "dimensions.py", "table", tag, str(sign), "4", str(y), file],
        tag + ".sizes",
    )
    return file


def projection(log):
    rows = [
        list(map(int, line.split(":")[1].split()))
        for line in log.splitlines()
        if line.startswith("image ")
    ]
    assert len(rows) == 6 and all(len(v) == 3 for v in rows)
    # The first and last three rows record a relation between the three columns and their D images.
    mat = -nmod_mat(rows[:3], 251) * nmod_mat(rows[3:], 251).inv()
    assert mat.tolist() == [[135, 88, 137], [97, 121, 144], [91, 211, 63]]
    assert mat.rank() == 2 and mat * mat == 34 * mat
    lowest = nmod_mat([[48], [-21], [1]], 251)
    assert not (mat * lowest).rank()
    print("D", mat.tolist(), "rank", mat.rank(), "D^2 = 34 D")
    print("kernel", 48, -21, 1)


def parents(d):
    opts = options(d)
    for tag, b, y, incoming, outgoing, copies in [
        ("HHE", 0, 10, 129, 1443, 0),
        ("HHF", 1, 11, 1242, 8189, 0),
        ("HHG", 1, 13, 21419, 56762, 3),
        ("HGF", 1, 13, 42283, 75229, 3),
        ("HGG", 1, 13, 23977, 50986, 4),
        ("HGE", 1, 13, 40042, 60435, 5),
        ("HHH", 1, 14, 26040, 52974, 0),
    ]:
        opts.update(SIGN_ONLY=b, LAST_Y=y, SIZES=sizes(d, tag, b, y + 1))
        log = run(d, ["./kernel", "table", tag], tag + ".ranks", **opts)
        r = pcode(log)
        assert r[y - 1][0] == incoming and r[y] == (outgoing, copies)
        if tag == "HHH":
            assert r[11] == (1526, 0) and r[12] == (8302, 0) and r[13] == (26040, 3)
            print("HHH", 13, 34345, 8302, 26040, 3)
        print(tag, y, incoming + outgoing + copies, incoming, outgoing, copies)


def lowest(d):
    opts = options(d)
    opts.update(SIZES=d / "HHH.keys")
    cmd = ["./kernel", "table", "HHH"]
    (d / "piv.HHH.1.13").rename(d / "plain.13")
    log = run(d, cmd, "source.log", LAST_Y=13, AUGMENT=13, **opts)
    assert (
        "total 8302 + rank 26040 + free 3 = 34345 + 0" in log
        and "verified on all 79014 rows" in log
    )
    (d / "solution.bin").rename(d / "HHH.seed")
    assert (
        sha(d / "HHH.seed")
        == "69396fca04f5ce1d8299275b06bb62d147e6a013d2322f49643bbe3e3394cf0d"
    )
    s = (d / "HHH.seed").read_bytes()
    assert len(s) == 3 * 34345 + 4 and struct.unpack("i", s[:4])[0] == 3
    print("source", sha(d / "HHH.seed"), "verified on 79014 rows")
    (d / "first.bin").write_bytes(s[4:])
    v = run(
        d, ["./transfer", "HHH", "1", "13", "0", "3"], "action.log", IMAGES=1, **opts
    )
    assert "combined 34345 x 6" in v
    assert (
        sha(d / "augmented.bin")
        == "fff406feda7d2a373c1fe8b89f7ef768e4935f0739ed3edc81b7ee4cb7cf9e79"
    )
    print("source and D", sha(d / "augmented.bin"))
    (d / "piv.HHH.1.12").rename(d / "plain.12")
    log = run(
        d,
        cmd,
        "quot.log",
        LAST_Y=12,
        AUGMENT=12,
        COLUMNS=6,
        EXTRA="augmented.bin",
        **opts,
    )
    line = "total 1526 + rank 8305 + free 3 = 9828 + 6"
    assert line in log and "verified on all 34345 rows" in log
    print(line, "verified on 34345 rows")
    projection(log)
    for y in (12, 13):
        (d / f"plain.{y}").rename(d / f"piv.HHH.1.{y}")
    for name in ("first", "augmented", "solution"):
        (d / f"{name}.bin").rename(d / f"{name}.source")


def validate_first(d):
    for filename, expected in [
        ("casimir", "8e8306a14a7bda6d088ee2a19a8ac4d873e804f7a17aca2e47d2e5015c20c450"),
        (
            "first.bin",
            "a279def97f8252de4695db5c73f250006ae87cb04051d3d146a3767a0fd030a4",
        ),
        (
            "augmented.bin",
            "8a061e8de8276725397d66a65a885517c64a7ac68993fd3f649477378c9cd097",
        ),
    ]:
        assert sha(d / filename) == expected
        print(filename, expected)
    assert (
        "three source cycles and first images closed on 79014 and 3461739 rows"
        in (d / "image.log").read_text()
    )
    assert "combined 2104471 x 6" in (d / "transfer.log").read_text()
    assert pcode((d / "lower.log").read_text())[11] == (209998, 0)
    log = (d / "minor.log").read_text()
    line = "total 209998 + rank 681933 + free 3 = 891928 + 6"
    assert line in log and "verified on all 2104471 rows" in log
    print("closure", 79014, 3461739)
    print(line, "verified on", 2104471, "rows")
    projection(log)
    print("GGGB", 12, "split rank", 891928 - 209998, "cohomology", 0)
    print("d1 rank", 681933 - (891928 - 209998), "kernel", 0)


def target(d):
    opts = options(d)
    opts.update(SIZES=sizes(d, "GGGB", 1, 14))
    run(d, [*PY, HERE / "casimir.py", d, "3"])
    run(d, ["./first"], "image.log", **opts)
    run(
        d, ["./transfer", "GGGB", "1", "13", "0", "3"], "transfer.log", IMAGES=1, **opts
    )
    cmd = ["./kernel", "table", "GGGB"]
    run(d, cmd, "lower.log", LAST_Y=11, **opts)
    run(
        d,
        cmd,
        "minor.log",
        LAST_Y=12,
        AUGMENT=12,
        COLUMNS=6,
        EXTRA="augmented.bin",
        **opts,
    )
    validate_first(d)


def source(d, first=False):
    setup(d)
    build(d, ("kernel", "transfer", "first") if first else ("kernel", "transfer"))
    parents(d)
    lowest(d)
    if first:
        target(d)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", type=Path)
    parser.add_argument(
        "--first", action="store_true", help="also calculate the first differential"
    )
    args = parser.parse_args()
    if args.work:
        args.work.mkdir()
        source(args.work.resolve(), args.first)
    else:
        with TemporaryDirectory() as tmp:
            source(Path(tmp).resolve(), args.first)
