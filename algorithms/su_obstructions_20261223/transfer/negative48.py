"""Test the negative adjoint and decuplet against lower survivors."""

import argparse
import gzip
import json
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import nmod_mat

from ihf import HERE, action, build, pcode, run, sha, table
from primaries.verify import PREVIOUS, code

if not __debug__:
    raise RuntimeError("enable assertions")

# Diagram, length, preceding and outgoing split ranks, independent cycles.
SEEDS = [
    ("GDD", 10, 1073, 1822, 1),
    ("HDD", 11, 1920, 3017, 1),
    ("HED", 11, 4513, 8816, 2),
    ("HEE", 11, 3582, 8977, 2),
    ("HFD", 11, 5252, 13336, 1),
    ("IED", 11, 2374, 7905, 2),
    ("IEE", 12, 7204, 16123, 5),
]


def start(d):
    old = {code(a["t"]): a for a in json.load(gzip.open(PREVIOUS))}
    for t, y, i, j, n in SEEDS:
        if t != "IEE":
            assert old[t]["opposite"][y] == n
        opts = dict(
            SU_RUNS=d / "frames",
            THRESH=515 if t == "IEE" else 520,
            SIGN_ONLY=1 - y % 2,
            AUGMENT=y,
            LAST_Y=y,
        )
        if t == "IEE":
            opts.update(FRAME_MIB=110, KEEP=300, STREAM=8300, CHUNK=1216, SLAB=233)
        log = run(d, ["./kernel", "table", t], t + ".log", **opts)
        assert (
            f"total {i} + rank {j} + free {n} = {i + j + n} + 0" in log
            and "verified on all" in log
        )
        f = d / (t + ".seed")
        (d / "solution.bin").rename(f)
        print(t, y, i, j, n, sha(f))
    assert (
        sha(d / "IEE.seed")
        == "9c3da14be6b584cdd8d68ddcd2598d4523760883a56dbf576b2a9c21d2d78bca"
    )


def ranks(d):
    for t, k, i, j, h in [
        ("IHG", 30470, 106606, 243696, 2),
        ("JGG", 17993, 71904, 184162, 6),
    ]:
        log = run(
            d, ["./kernel", "table", t], t + ".split", LAST_Y=14, **action(d, t, 1)
        )
        r = pcode(log)
        assert [r[y] for y in range(12, 15)] == [
            (k, 0),
            (i, 3 if t == "IHG" else 0),
            (j, h),
        ]
        print(t, 1, 14, i + j + h, i, j, h)


def verify(d):
    shutil.copyfile(HERE / "words/negative48.txt", d / "plan")
    assert (
        sha(d / "plan")
        == "6924f9d4df1901983ebea3418c2b8f8edbef8873e54c646db4e5d6fad0ce1dfd"
    )
    keys = set()
    for tag in ("IHG", "JGG", "IHF"):
        for row in action(d, tag, 1)["SIZES"].read_text().splitlines():
            keys.add(row)
    (d / "sizes").write_text("".join(s + "\n" for s in sorted(keys)))
    opts = dict(
        SU_RUNS=d / "frames",
        THRESH=520,
        FRAME_MIB=100,
        STREAM=10800,
        CHUNK=1984,
        KEEP=325,
        SLAB=280,
    )
    v = run(d, ["./mixtures"], "products.log", SIZES=d / "sizes", **opts)
    assert "82 of 83 IHG 14 350304 x 3" in v and "83 of 83 JGG 14 256072 x 7" in v
    for t, k, i, j, w, h, n, sha_expected in [
        (
            "IHG",
            30470,
            106606,
            137079,
            3,
            2,
            350304,
            "ff66dd584ede11c98ac799b41ebb3ee053de9fbe9b8d0fcd899bf6f8622345e7",
        ),
        (
            "JGG",
            17993,
            71904,
            89897,
            7,
            6,
            256072,
            "512e75a6d4158a3073aa80d739ccb79370a77332983e5a1565f2dfcceb501855",
        ),
    ]:
        f = d / (t + ".cols")
        assert sha(f) == sha_expected and f.stat().st_size == w * n
        print(t, n, w, sha(f))
        pivot = d / f"piv.{t}.1.13"
        pivot.rename(d / (t + ".plain"))
        try:
            v = run(
                d,
                ["./kernel", "table", t],
                t + ".minor",
                LAST_Y=13,
                AUGMENT=13,
                COLUMNS=w,
                EXTRA=f,
                SIGN_ONLY=1,
                SIZES=d / (t + ".1.keys"),
                **opts,
            )
        finally:
            (d / (t + ".plain")).rename(pivot)
        free = j + w - k - i - h
        line = f"total {k} + rank {i + h} + free {free} = {j} + {w}"
        assert line in v and f"verified on all {n} rows" in v
        rows = [
            list(map(int, x.split(":")[1].split()))
            for x in v.splitlines()
            if x.startswith("image ")
        ]
        assert len(rows) == w and all(len(row) == free for row in rows)
        assert nmod_mat(rows, 251).rank() == 1 and any(rows[-1]) and w == h + 1
        print(
            t, line, "verified", n, "projection rank", 1, "independent", list(range(h))
        )


def check(d):
    table(d)
    build(d, ("kernel", "mixtures"))
    start(d)
    ranks(d)
    verify(d)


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
