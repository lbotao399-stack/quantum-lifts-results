"""Determine the entire positive level-42 first target by product columns."""

import argparse
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory
from flint import nmod_mat

from verify import HERE, PY, build, run
from lineage import pcode, cartan
from primaries.verify import make_table, sha

if not __debug__:
    raise RuntimeError("enable assertions")


def verify(d):
    make_table(d / "table", 251)
    assert (
        sha(d / "table")
        == "fb75320b58c02769804241aebff4f687fdd3ee959f8131c9f60b056696aa34e4"
    )
    print("table", sha(d / "table"))
    (d / "frames").mkdir()
    build(d, ("mixtures", "kernel"))
    cartan(d, [("FFFB", 12, 24)])
    shutil.copyfile(HERE / "words/FFFB12.txt", d / "plan")
    assert (
        sha(d / "plan")
        == "d8578be28e258b84a271578ca7dd4e5543db754ed0bd8bf7ec83c904fbfe90dc"
    )
    run(
        d,
        [*PY, HERE / "dimensions.py", "table", "FFFB", "0", "6", "13", "sizes"],
        "layout",
    )
    opts = dict(
        SU_RUNS=d / "frames",
        SIZES=d / "sizes",
        THRESH=520,
        FRAME_MIB=96,
        STREAM=10500,
        CHUNK=1984,
        KEEP=325,
        SLAB=280,
        SIGN_ONLY=0,
    )
    log = run(d, ["./mixtures", "stable"], "products", **opts)
    assert "483 of 483 FFFB 12 453549 x 44" in log
    assert (
        sha(d / "FFFB.cols")
        == "50efc0c7dd03108b73b970e86ab5767d3514eb218f44beff06381ff4e62cf5f6"
    )
    print("FFFB 12", 453549, 44, sha(d / "FFFB.cols"))
    cmd = ["./kernel", "table", "FFFB"]
    v = run(d, cmd, "regular", LAST_Y=12, **opts)
    r = pcode(v)
    assert [r[j] for j in range(10, 13)] == [(70893, 4), (177066, 2), (276454, 29)]
    print("FFFB 12", 453549, 177066, 276454, 29)
    pivot = d / "piv.FFFB.0.11"
    pivot.rename(d / "plain.11")
    try:
        log = run(
            d,
            cmd,
            "minor",
            LAST_Y=11,
            AUGMENT=11,
            COLUMNS=44,
            EXTRA="FFFB.cols",
            **opts,
        )
    finally:
        (d / "plain.11").rename(pivot)
    validate(log)


def validate(log):
    line = "total 70893 + rank 177095 + free 17 = 247961 + 44"
    assert line in log and "verified on all 453549 rows" in log
    rows = [
        list(map(int, x.split(":")[1].split()))
        for x in log.splitlines()
        if x.startswith("image ")
    ]
    assert len(rows) == 44 and all(len(row) == 17 for row in rows)
    assert nmod_mat(rows, 251).rank() == 15
    print(line, "verified on", 453549, "rows")
    print(
        "projection",
        15,
        "product rank",
        44 - 15,
        "excess over diagonal modulo 251",
        44 - 15 - 24,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--work", type=Path)
    args = p.parse_args()
    if args.work:
        args.work.mkdir()
        verify(args.work.resolve())
    else:
        with TemporaryDirectory() as tmp:
            verify(Path(tmp).resolve())
