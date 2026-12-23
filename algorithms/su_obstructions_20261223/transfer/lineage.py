"""Reconstruct explicit products in three signed multiplicity spaces."""

import argparse
import gzip
import json
import re
import shutil
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from verify import BASE, CXX, HERE, LIB, PY, WINDOW, build, run, table
from primaries.verify import PREVIOUS, code

if not __debug__:
    raise RuntimeError("enable assertions")


def census():
    old = {code(v["t"]): v for v in json.load(gzip.open(PREVIOUS))}
    for tag, y, h in (
        ("GDD", 10, 1),
        ("HEE", 11, 2),
        ("FEEA", 11, 1),
        ("EEEA", 11, 0),
        ("FEDA", 11, 0),
        ("FEE", 11, 0),
    ):
        assert old[tag]["opposite"][y] == h
    print("through 36", sha256(PREVIOUS.read_bytes()).hexdigest())


def cartan(d, tests=(("JFF", 13, 4), ("FFFAA", 10, 10), ("FFFAA", 12, 29))):
    at = d / "cart"
    at.mkdir()
    run(
        at,
        [
            CXX,
            "-O3",
            "-std=c++17",
            WINDOW / "solve.cpp",
            *[
                BASE / (s + ".cpp")
                for s in "differential slots prefix tail products generated rank cartan".split()
            ],
            *LIB,
            "-o",
            "diagonal",
        ],
    )
    run(
        at,
        [*PY, BASE / "cartan.py", "table", *sorted({t for t, _, _ in tests})],
        "plan",
    )
    result = run(at, ["./diagonal", "table"], "ranks")
    for tag, y, k in tests:
        row = next(line for line in result.splitlines() if line.startswith(tag + " "))
        assert f" {y}:{k}/" in row
        print("Cartan", tag, y, k)


def pcode(v):
    return {
        int(i): (int(a), int(b))
        for i, a, b in re.findall(r"^component (\d+) (\d+) (\d+) ", v, re.M)
    }


def check(d):
    (d / "frames").mkdir()
    opts = dict(
        SU_RUNS=d / "frames",
        THRESH=520,
        FRAME_MIB=108,
        STREAM=10040,
        CHUNK=1472,
        KEEP=360,
        SLAB=265,
    )
    for tag, b, y, a, g, h in (
        ("GDD", 1, 10, 1073, 1822, 1),
        ("HEE", 0, 11, 3582, 8977, 2),
    ):
        log = run(
            d,
            ["./kernel", "table", tag],
            tag + ".log",
            SIGN_ONLY=b,
            LAST_Y=y,
            AUGMENT=y,
            **opts,
        )
        assert f"total {a} + rank {g} + free {h} = {a + g + h} + 0" in log
        assert "verified on all" in log
        (d / "solution.bin").rename(d / (tag + ".seed"))
        print(tag, y, a, g, h)
    for tag, b, end, ranks, counts in (
        (
            "JFF",
            1,
            15,
            {
                11: (3886, 0),
                12: (19700, 2),
                13: (55975, 4),
                14: (103565, 6),
                15: (130333, 0),
            },
            [(14, 6)],
        ),
        (
            "FFFAA",
            0,
            13,
            {
                9: (22497, 0),
                10: (91247, 11),
                11: (220625, 1),
                12: (341987, 33),
                13: (354422, 0),
            },
            [(10, 11), (12, 33)],
        ),
    ):
        sizes = d / (tag + ".sizes")
        run(
            d,
            [
                *PY,
                HERE / "dimensions.py",
                "table",
                tag,
                str(b),
                "5",
                str(end + 1),
                sizes,
            ],
            tag + ".layout",
        )
        settings = {**opts, "SIZES": sizes, "SIGN_ONLY": b}
        cmd = ["./kernel", "table", tag]
        row = pcode(run(d, cmd, tag + ".log", LAST_Y=end, **settings))
        assert all(row.get(y) == v for y, v in ranks.items())
        print(tag, sorted(ranks.items()))
        for y, n in counts:
            name = tag + str(y)
            shutil.copyfile(HERE / "words" / (name + ".txt"), d / "plan")
            w = run(d, ["./words", str(b)], name + ".words", **settings)
            assert f"closed {tag} " in w and "all products" in w
            data = d / "marked.bin"
            assert data.stat().st_size == n * (row[y - 1][0] + row[y][0] + n)
            print(name, *w.splitlines()[-3:-1], sha256(data.read_bytes()).hexdigest())
            piv = d / f"piv.{tag}.{b}.{y - 1}"
            plain = piv.with_suffix(".plain" + str(y - 1))
            piv.rename(plain)
            v = run(
                d,
                cmd,
                name + ".minor",
                LAST_Y=y - 1,
                AUGMENT=y - 1,
                COLUMNS=n,
                EXTRA=data,
                **settings,
            )
            plain.rename(piv)
            lower = row[y - 2][0]
            rank = row[y - 1][0] + n
            h = row[y - 1][1]
            line = (
                f"total {lower} + rank {rank} + free {h} = {lower + rank + h - n} + {n}"
            )
            assert line in v and f"augmented {h} from 0 excluding {n}" in v
            assert f"verified on all {rank + row[y][0]} rows" in v
            print(line)
    print("All 50 columns accounted for in the three tested spaces.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", type=Path, help="keep the files in a new directory")
    args = parser.parse_args()

    def compute(d):
        census()
        cartan(d)
        table(d)
        check(build(d, ("kernel", "words")))

    if args.work:
        args.work.mkdir()
        compute(args.work.resolve())
    else:
        with TemporaryDirectory() as tmp:
            compute(Path(tmp).resolve())


if __name__ == "__main__":
    main()
