"""Two lowest SU(3) copies and the common translation chain."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys
from contextlib import redirect_stdout
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
WINDOW = HERE.parents[1] / "su3_window_20261221"
sys.path[:0] = [str(HERE), str(WINDOW), str(WINDOW.parent / "su_windows_20261220")]
import characters as c  # noqa: E402
import relations  # noqa: E402
from level36 import run as build36, parent_columns  # noqa: E402
from window import shape, code, level  # noqa: E402
from replay import CXX, LIB, BASE, PY, call  # noqa: E402
import tables  # noqa: E402

if not __debug__:
    raise ValueError("enable assertions")
PREVIOUS = WINDOW / "level36/data/su3-36.json.gz"
TARGETS = {
    ("GFF", 0, 12): (8705, 13938, 2),
    ("GGF", 0, 12): (9187, 18844, 2),
    ("GGG", 0, 12): (4125, 10374, 3),
    ("GGE", 0, 10): (743, 3912, 0),
    ("GGG", 1, 11): (1096, 4119, 1),
}


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def historical():
    prior = {code(a["t"]): a for a in json.load(gzip.open(PREVIOUS))}
    assert min(level(a["t"]) for a in prior.values() if a["H"] != a["stable"]) == 24
    assert prior["GGD"]["H"][9] == 0
    assert prior["FFF"]["H"][12] == 0
    assert prior["GFE"]["H"][12] == prior["GFE"]["stable"][12] == 1
    assert prior["FFF"]["H"][11] == 2 and prior["FFF"]["proper_by_sign"][11] == [0, 1]
    assert prior["FFE"]["H"][11] == prior["FFE"]["products"][11] == 1
    assert all(prior["FFF"]["opposite"][k] == 0 for k in (11, 12))
    for tag, k, n in [("FFE", 10, 2), ("GFD", 10, 8), ("FFD", 9, 2), ("GFC", 9, 2)]:
        a = prior[tag]
        assert a["H"][k] == a["stable"][k] == n
    print("through 36", sha(PREVIOUS))
    return prior


def build(w):
    build36.build(w)
    # Keep the identical Cartan operator calculation through twelve letters.
    src = WINDOW / "level34"
    data = (src / "maps.cpp").read_text()
    assert data.count("y > 9") == 1
    (w / "maps12.cpp").write_text(data.replace("y > 9", "y > 12"))
    flags = [CXX, "-std=c++17", "-O3", "-I", src, "-I", BASE]
    call(
        w,
        [
            *flags,
            "maps12.cpp",
            BASE / "differential.cpp",
            *[n + ".o" for n in "solve slots prefix tail products rank".split()],
            *LIB,
            "-o",
            "maps12",
        ],
    )
    d = w / "combined"
    prior = (d / "supplement.cpp").read_text()
    stop = '#include "augmented.hpp"'
    assert prior.count(stop) == 1
    (d / "dual.cpp").write_text(
        prior.split(stop)[0] + (HERE / "witness.cpp").read_text()
    )
    call(
        d,
        [
            *flags,
            "dual.cpp",
            "rank.cpp",
            "products.cpp",
            "endpoints.cpp",
            *[w / (n + ".o") for n in ("solve", "slots", "prefix")],
            *LIB,
            "-o",
            w / "wit",
        ],
    )


def diagonal(w, prior):
    d = w / "cartan12"
    d.mkdir()
    with redirect_stdout(sys.stderr):
        call(d, [*PY, BASE / "cartan.py", "table", "GGG", "HFF"])
        call(d, [w / "cartan", "table"], "log")
    dims = {}
    for ln in (d / "table").read_text().split("-1\n")[-1].splitlines()[1:]:
        a = list(map(int, ln.split()))
        dims[code(a[1 : a[0] + 1])] = a[a[0] + 5 :: 2]
    assert dims["GFF"][12] == 0
    with (d / "lower").open("w") as out:
        for line in (d / "routes").read_text().splitlines():
            r = json.loads(line)
            s, y, n = code(r["t"]), r["Y"], r["cartan"]
            if s in prior and len(s) <= 3 and y <= 12 and sum(r["t"]) - y <= 7:
                print(s, y, n, file=out)
    with redirect_stdout(sys.stderr):
        call(d, [w / "maps12", "table", "lower", "maps.txt"])
    print("Cartan", sha(d / "maps.txt"))
    relations.test(d, PREVIOUS)


def make_table(path, prime):
    # Include the full shapes needed later for the page calculations.
    base = tables.setup

    def setup(*args):
        base(*args)
        diagram = sorted(
            set().union(*(tables.c.shapes(shape(t)) for t in ("GGG", "FFFB", "EEEBB"))),
            key=lambda z: (sum(z), z),
        )
        assert len(diagram) == 286
        tables.c.diagrams = lambda _: diagram

    tables.setup = setup
    try:
        with redirect_stdout(sys.stderr):
            tables.build("SU3", 42, prime, 1, path)
    finally:
        tables.setup = base


def bounds(w, p):
    d = w / str(p)
    d.mkdir()
    path = d / "table"
    make_table(path, p)
    print(p, "table", sha(path))
    found = {}
    for (tag, b, y), expected in TARGETS.items():
        last = y + int(expected[2] > 0)
        name = tag + str(b)
        with redirect_stdout(sys.stderr):
            call(
                d,
                [w / "signed", "table", tag],
                name,
                SIGN_ONLY=str(b),
                LAST_Y=str(last),
                STREAM="11000",
                CHUNK="640",
                KEEP="420",
            )
        (line,) = [
            row for row in (d / name).read_text().splitlines() if row.startswith("row ")
        ]
        fields = line.split(" elapsed")[0].split()
        assert fields[:3] == ["row", tag, str(b)]
        z = list(map(int, fields[3:]))
        assert len(z) == 2 * (last + 1) and min(z) >= 0
        dims = c.cochains(3, shape(tag))
        for i in range(last + 1):
            assert dims[i][b] == (z[2 * i - 2] if i else 0) + z[2 * i] + z[2 * i + 1]
        assert tuple(z[2 * y - 2 : 2 * y - 1] + z[2 * y : 2 * y + 2]) == expected
        if expected[2] > 0:
            assert z[2 * y - 1] == z[2 * y + 3] == 0
        print(p, tag, (-1) ** b, y, dims[y][b], *expected)
        found[name] = z
    return found


def dual(w):
    d = w / "251"
    rows = parent_columns.previous()
    # Use only the four cubic products. No selection on their final rank.
    for tag in ("GFD", "FFE"):
        del rows[shape(tag)]
    plan = d / "plan"
    parent_columns.make(plan, rows, [("GFF", 12, 0, [])])
    assert plan.read_text().splitlines()[-2:] == ["FFD 1 9 3 0 2", "GFC 1 9 3 0 2"]
    with redirect_stdout(sys.stderr):
        call(d, [w / "wit", "table", "plan"], "witness")
    print("cubic parent instructions", sha(plan))
    print((d / "witness").read_text(), end="")
    for name in ("GFF", "GGF", "GGG"):
        for ext in (".cycles", ".dual"):
            f = d / (name + ext)
            assert f.read_bytes() == gzip.decompress(
                (HERE / "data" / (f.name + ".gz")).read_bytes()
            )
            print(sha(f), f.name)


def run():
    prior = historical()
    with TemporaryDirectory() as tmp:
        w = Path(tmp).resolve()
        with redirect_stdout(sys.stderr):
            build(w)
        diagonal(w, prior)
        assert bounds(w, 251) == bounds(w, 239)
        dual(w)
    print("lowest positive copies at length 12 in GFF, GGF, GGG", 1, 0, 1)


if __name__ == "__main__":
    run()
