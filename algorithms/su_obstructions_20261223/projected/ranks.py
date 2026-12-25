"""Adjacent signed split ranks for the four-colour singlet."""

import argparse
import gzip
import json
import re
from pathlib import Path
from tempfile import TemporaryDirectory

from hidden import digest, dimensions
from ward import HERE, PY, build, run

if not __debug__:
    raise RuntimeError("enable assertions")


def early():
    file = HERE.parents[1] / "su4_window_20261221/level30/data/su4-30.json.gz"
    data = json.load(gzip.open(file))
    outside = []
    by_name = {}
    for a in data:
        t = a["t"]
        tag = "".join(chr(k + 64) for k in t)
        by_name[tag] = a
        if a["H"] != a["stable"]:
            outside.append(2 * sum(t) + sum(t[3:]))
    assert min(outside) == 28
    print("first outside stable", min(outside))
    for tag, y, sign, n, i, j in [
        ("FFC", 10, 1, 13786, 4314, 9472),
        ("FFB", 9, 0, 2227, 483, 1744),
    ]:
        a = by_name[tag]
        assert a["C"][y][sign] == n == i + j
        assert [a["rank_by_sign"][z][sign] for z in (y - 1, y)] == [i, j]
        print(tag, sign, y, n, i, j, 0)


def inspect(log, tag):
    (row,) = re.findall(r"^row " + tag + r" 0 ((?:\d+ )+?)elapsed", log, re.M)
    data = list(map(int, row.split()))
    assert len(data) % 2 == 0
    ranks = list(zip(data[::2], data[1::2]))
    print("row", tag, 0, *data, flush=True)
    return ranks


def bound(ranks, y, n, i, j, h):
    assert ranks[y - 1][0] == i
    assert ranks[y] == (j, h)
    assert n == i + j + h


def verify(tag, log):
    rows = inspect(log, tag)
    if tag == "FFF":
        bound(rows, 12, 80670, 29105, 51550, 15)
        bound(rows, 13, 109428, 51550, 57877, 1)
        bound(rows, 14, 97902, 57877, 40011, 14)
    elif tag == "EEEB":
        bound(rows, 11, 554872, 210369, 344503, 0)
        bound(rows, 12, 700509, 344503, 355786, 220)
        bound(rows, 13, 585337, 355786, 229551, 0)
    elif tag == "DDDBB":
        bound(rows, 11, 792081, 402674, 389407, 0)
        bound(rows, 12, 622050, 389407, 232551, 92)
    elif tag == "FFE":
        bound(rows, 13, 103882, 56974, 46908, 0)
    elif tag == "FFD":
        bound(rows, 11, 49021, 18321, 30700, 0)
    elif tag == "BBBBBBB":
        bound(rows, 10, 5279, 3486, 1792, 1)
    else:
        assert tag == "CCCBBB"
        bound(rows, 11, 141261, 90611, 50650, 0)
    return rows


def cases(d, choice):
    early()
    later = choice == "later"
    args = ["--later"] if later else []
    run(d, [*PY, HERE / "colour4.py", *args, d / "table"])
    assert digest(d / "table") == (
        "1cf5e3f53b0bc828a4b5de2f83c1ee97a8c0591e30ae4f9ea12f90e714ba53d2"
        if later
        else "d39d6c1552a70f9d88408d2024b1b91b78c57d0a1343acf87e88a86b20148d65"
    )
    build(d, ("kernel",))
    (d / "frames").mkdir()
    last = {"FFF": 14, "EEEB": 13, "DDDBB": 12}
    tasks = (
        [("BBBBBBB", 10), ("FFD", 11), ("FFE", 13), ("CCCBBB", 11)]
        if later
        else [(choice, last[choice])]
    )
    for tag, y in tasks:
        v = run(
            d,
            ["./kernel", "table", tag],
            tag + ".split",
            SU_RUNS=d / "frames",
            SIZES=dimensions(d, tag, y + 1),
            SIGN_ONLY=0,
            LAST_Y=y,
            THRESH=525,
            FRAME_MIB=112,
            STREAM=11000,
            CHUNK=1704,
            KEEP=352,
            SLAB=316,
        )
        verify(tag, v)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("case", choices=["FFF", "EEEB", "DDDBB", "later"])
    p.add_argument("--work", type=Path)
    args = p.parse_args()
    if args.work:
        args.work.mkdir()
        cases(args.work.resolve(), args.case)
    else:
        with TemporaryDirectory() as tmp:
            cases(Path(tmp).resolve(), args.case)
