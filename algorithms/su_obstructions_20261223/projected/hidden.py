"""Certify the two product directions invisible to diagonal evaluation."""

import gzip
import json
import re
import shutil
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import nmod_mat

from ward import HERE, PY, build, run

if not __debug__:
    raise RuntimeError("enable assertions")


def digest(p):
    h = sha256(p.read_bytes()).hexdigest()
    print(p.name, h)
    return h


def previous():
    root = HERE.parents[1] / "su4_window_20261221"
    old = root / "level30/data/su4-30.json.gz"
    digest(old)
    by_name = {
        "".join(chr(64 + h) for h in a["t"]): a for a in json.load(gzip.open(old))
    }
    for tag, h in [("DDDB", 0), ("EDCB", 12), ("EDDA", 11), ("EEE", 4)]:
        a = by_name[tag]
        n = a["C"][12][0]
        ranks = [a["rank_by_sign"][i][0] for i in (11, 12)]
        assert a["H"][12] == a["stable"][12] == n - sum(ranks) == h
        print(tag, 12, n, *ranks, h)
    log = root / "level31/data/ranks-251.txt"
    digest(log)
    (row,) = (s for s in log.read_text().splitlines() if s.startswith("row EEDA 0 "))
    data = list(map(int, row.split()[3:]))
    assert data[22:26] == [47168, 0, 25705, 54]
    print("EEDA", 12, 72927, 47168, 25705, 54)


def setup(d, names):
    for name in names:
        shutil.copyfile(HERE / name, d / name)
    (d / "frames").mkdir()
    run(d, [*PY, HERE / "colour4.py", d / "table"])
    assert (
        digest(d / "table")
        == "d39d6c1552a70f9d88408d2024b1b91b78c57d0a1343acf87e88a86b20148d65"
    )


def dimensions(d, tag, end):
    path = d / (tag + ".keys")
    run(
        d,
        [*PY, HERE / "open4.py", "table", tag, "0", "5", str(end), path],
        tag + ".sizes",
    )
    return path


def hidden(d):
    previous()
    setup(d, [])
    build(d, ("kernel", "mixtures"))
    shutil.copyfile(HERE / "plan.txt", d / "plan")
    digest(d / "plan")
    opts = dict(SU_RUNS=d / "frames", THRESH=520)
    log = run(d, ["./mixtures"], "products.log", **opts)
    assert "247 of 250 EDDB 12 128506 x 60" in log
    assert "250 of 250 EEEA 12 108607 x 60" in log
    for tag, cols, inc, rank, n, rows in [
        (
            "EDDB",
            "b9591e8952791c27f843e0fb00cf11a5b5251e961018286e0635bda97b1a35ab",
            99128,
            85387,
            184464,
            128506,
        ),
        (
            "EEEA",
            "eba98e94b58fe02d4e7b82f21b0b7bc2484893090189d71d03d1febbf84fd09f",
            46383,
            60407,
            106739,
            108607,
        ),
    ]:
        assert digest(d / (tag + ".cols")) == cols
        log = run(
            d,
            ["./kernel", "table", tag],
            tag + ".minor",
            SIZES=dimensions(d, tag, 12),
            SIGN_ONLY=0,
            FRAME_MIB=109,
            STREAM=12660,
            CHUNK=1848,
            KEEP=446,
            SLAB=364,
            LAST_Y=11,
            AUGMENT=11,
            COLUMNS=60,
            EXTRA=tag + ".cols",
            **opts,
        )
        line = f"total {inc} + rank {rank} + free 9 = {n} + 60"
        assert line in log and f"verified on all {rows} rows" in log
        proj = [
            list(map(int, line.split(":")[1].split()))
            for line in log.splitlines()
            if line.startswith("image ")
        ]
        assert len(proj) == 60 and all(len(row) == 9 for row in proj)
        assert nmod_mat(proj, 251).rank() == 9
        m = re.search(r"^component 10 (\d+) ", log, re.M)
        assert m and int(m.group(1)) == inc
        assert rank + inc - n == 51
        print(tag, line, "verified", rows, "kernel projection 9, products 51")
    assert (2 * 15 + 1 - 3 - 2, 16 - (-2)) == (26, 18)
    print("two independent translated kernel classes, 218 + 2 = 220")


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        hidden(Path(tmp).resolve())
