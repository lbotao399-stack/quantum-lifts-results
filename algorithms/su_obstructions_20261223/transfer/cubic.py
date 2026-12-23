"""Stable relation test at HFFB and an independent replay at GFFB."""

import argparse
import gzip
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from verify import BASE, CXX, LIB, PY, HERE, WINDOW, run, shape
from primaries.verify import PREVIOUS, sha

sys.path.insert(0, str(HERE.parent / "quadratic"))
import present  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def tools(d, excess=9):
    source = WINDOW / "level34"
    text = (source / "maps.cpp").read_text()
    assert text.count("y > 9") == text.count("- y > 7") == 1
    (d / "maps.cpp").write_text(
        text.replace("y > 9", "y > 14").replace("- y > 7", f"- y > {excess}")
    )
    shared = ["solve", "differential", "slots", "prefix", "tail", "products", "rank"]
    flags = [CXX, "-std=c++17", "-O3", "-I", source, "-I", BASE]
    run(
        d,
        [
            *flags,
            "-c",
            WINDOW / "solve.cpp",
            *[BASE / (x + ".cpp") for x in shared[1:]],
        ],
    )
    for exe, files in [
        ("evaluate", [BASE / "cartan.cpp", BASE / "generated.cpp"]),
        ("operators", ["maps.cpp"]),
    ]:
        run(d, [*flags, *files, *[x + ".o" for x in shared], *LIB, "-o", exe])


def cubic(d, prior, todo, cart, control):
    data, pairs, D = present.reduce_all(d, prior, todo, cart, control)
    assert len(pairs) == 10120
    for key, expected in {
        ("HGE", 11): (16, 13, 3, 3),
        ("IGD", 11): (19, 17, 2, 2),
        ("HGF", 12): (13, 11, 2, 1),
        ("IGE", 12): (40, 30, 10, 10),
        ("IGF", 14): (76, 75, 1, 1),
        ("EEEB", 11): (138, 127, 11, 9),
        ("FFEB", 11): (342, 256, 86, 82),
        ("HEEB", 14): (1783, 1744, 39, 39),
        ("HFEB", 14): (3689, 3519, 170, 170),
        ("HFFB", 14): (1857, 1787, 70, 70),
        ("IGG", 14): (19, 18, 1, 0),
    }.items():
        assert data[key] == expected, (key, data[key])
        print(*key, *expected)
    r = present.r
    q, n = r.flint(D[shape("EEEB"), 11]).nullspace()
    assert n == 2
    V = np.array(q.tolist(), np.int64)[:, :n]
    for s, t in zip(("EEEB", "FEEB", "FFEB"), ("HEEB", "HFEB", "HFFB")):
        a = shape(s), 11
        b = shape(t), 14
        assert r.flint(V).rank() == 2 and not (D[a] @ V % 251).any()
        assert not (r.A[a, b] @ V % 251).any()
        print("two kernel columns", s, t, "image rank 0")
        if s != "FFEB":
            V = r.A[a, (shape("FEEB" if s == "EEEB" else "FFEB"), 11)] @ V % 251


def main(control, previous):
    prior = {tuple(a["t"]): a for a in json.load(gzip.open(PREVIOUS))}
    with TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        tools(root)
        for names, y, expected, count, test in [
            (["IGG", "HFFB"], 14, (1160, 27405, 575), 10120, cubic),
            (["HGG", "GFFB"], 13, (845, 14030, 334), 6592, present.test),
        ]:
            if y == 13 and not previous:
                continue
            d = root / str(y)
            d.mkdir()
            run(d, [*PY, BASE / "cartan.py", "table", *names])
            run(d, [root / "evaluate", "table"], "log")
            todo, cart = present.plan(
                d, prior, [(shape(s), y) for s in names], expected
            )
            run(d, [root / "operators", "table", "lower13", "maps13"], "count")
            assert int((d / "count").read_text().split()[0]) == count
            print("Cartan operations", count, sha(d / "maps13"))
            test(d, prior, todo, cart, control)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument(
        "--compare", action="store_true", help="verify the projection on small diagrams"
    )
    cli.add_argument(
        "--previous", action="store_true", help="also repeat the length 13 calculation"
    )
    args = cli.parse_args()
    main(args.compare, args.previous)
