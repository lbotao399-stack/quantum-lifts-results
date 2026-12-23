"""Check the three sign-negative quotients using the finite-colour split."""

import argparse
from contextlib import redirect_stdout
import gzip
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

from flint import nmod_mat as matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from singlet.verify import (  # noqa: E402
    BASE,
    CXX,
    LIB,
    PY,
    WINDOW,
    build as prepare,
    c,
    call,
    historical,
    sha,
    shape,
    tables,
)
import present  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def build(w):
    prepare(w)
    d = w / "combined"
    src = WINDOW / "level34"
    text = (src / "maps.cpp").read_text()
    assert text.count("y > 9") == 1 and text.count("- y > 7") == 1
    (w / "maps13.cpp").write_text(
        text.replace("y > 9", "y > 13").replace("- y > 7", "- y > 9")
    )
    flags = [CXX, "-std=c++17", "-O3", "-I", WINDOW / "level35", "-I", src, "-I", BASE]
    call(
        w,
        [
            *flags,
            "maps13.cpp",
            BASE / "differential.cpp",
            *[x + ".o" for x in "solve slots prefix tail products rank".split()],
            *LIB,
            "-o",
            "maps13",
        ],
    )
    shutil.copyfile(HERE / "basis.cpp", d / "basis.cpp")
    call(
        d,
        [
            *flags,
            "basis.cpp",
            "rank.cpp",
            "products.cpp",
            "memo.cpp",
            w / "prefix.o",
            *LIB,
            "-o",
            w / "basis",
        ],
    )


def diagonal(w, prior, control):
    d = w / "cartan13"
    d.mkdir()
    with redirect_stdout(sys.stderr):
        call(d, [*PY, BASE / "cartan.py", "table", "HGG", "GFFB"])
        call(d, [w / "cartan", "table"], "log")
    todo, cart = present.plan(d, prior)
    with redirect_stdout(sys.stderr):
        call(d, [w / "maps13", "table", "lower13", "maps13"], "count")
    assert (d / "count").read_text().split()[0] == "6592"
    print("Cartan operations", 6592, sha(d / "maps13"))
    present.test(d, prior, todo, cart, control)


def signed_table(path):
    base = tables.setup

    def setup(*args):
        base(*args)
        diagrams = sorted(tables.c.shapes(shape("HGG")), key=lambda t: (sum(t), t))
        assert len(diagrams) == 156
        tables.c.diagrams = lambda _: diagrams

    tables.setup = setup
    try:
        with redirect_stdout(sys.stderr):
            tables.build("SU3", 44, 251, 1, path)
    finally:
        tables.setup = base
    assert path.read_text().splitlines()[0] == "22 251 1 3 54"
    print("table", sha(path))


def history():
    data = historical()
    for name, y, sign, copies in [
        ("GFE", 10, 0, 2),
        ("FFE", 10, 0, 2),
        ("FFE", 11, 1, 1),
        ("FFF", 11, 1, 2),
        ("EEEB", 11, 1, 11),
        ("DDDBB", 10, 1, 0),
        ("GEE", 12, 1, 0),
        ("HED", 12, 1, 0),
        ("HEE", 12, 1, 1),
        ("HFD", 12, 1, 0),
        ("GFE", 12, 1, 0),
    ]:
        a = data[name]
        n = a["opposite"][y]
        assert (n if sign != y % 2 else a["H"][y] - n) == copies
        if name in {"FFE", "GFE", "FFF"} and y != 12:
            assert a["stable"][y] == copies - int(name == "FFF")
    assert data["EEEB"]["stable"][11] == 11
    return {shape(s): a for s, a in data.items()}


def signed(w, d):
    cases = [
        ("GGE", 0, 10, 10),
        ("HGD", 0, 10, 10),
        ("GGG", 1, 13, 13),
        ("GFF", 1, 11, 13),
        ("GGF", 1, 11, 13),
        ("HGE", 1, 11, 13),
        ("HFE", 1, 11, 13),
        ("HFF", 1, 12, 14),
        ("HGF", 1, 12, 14),
        ("HGG", 1, 12, 14),
    ]
    wanted = {
        "GGE": [0],
        "HGD": [0],
        "GGG": [0],
        "GFF": [2, 0, 0],
        "GGF": [1, 0, 0],
        "HGE": [3, 1, 5],
        "HFE": [6, 2, 1],
        "HFF": [2, 1, 0],
        "HGF": [1, 3, 0],
        "HGG": [0, 4, 0],
    }
    key = {"HFF": (26047, 37409), "HGF": (42283, 75229), "HGG": (23977, 50986)}
    for name, b, lo, last in cases:
        with redirect_stdout(sys.stderr):
            call(
                d,
                [w / "signed", "table", name],
                name,
                SIGN_ONLY=str(b),
                LAST_Y=str(last),
                STREAM="11500",
                CHUNK="1344",
                KEEP="660",
            )
        (line,) = [
            s for s in (d / name).read_text().splitlines() if s.startswith("row ")
        ]
        words = line.split(" elapsed")[0].split()
        assert words[:3] == ["row", name, str(b)]
        a = list(map(int, words[3:]))
        assert min(a) >= 0 and len(a) == 2 * (last + 1)
        assert a[2 * lo + 1 :: 2] == wanted[name]
        if name in ("GFF", "GGF"):
            assert not a[2 * lo - 1]
        if name in key:
            assert tuple(a[24:27:2]) == key[name]
        dims = c.cochains(3, shape(name))
        for y in range(last + 1):
            inc = a[2 * y - 2] if y else 0
            out, h = a[2 * y : 2 * y + 2]
            assert dims[y][b] == inc + out + h
            if y >= lo:
                print(name, (-1) ** b, y, dims[y][b], inc, out, h)


def verify_basis(w, d):
    with redirect_stdout(sys.stderr):
        call(
            d,
            [w / "basis", "table"],
            "basis.log",
            ALLROWS="1",
            STREAM="11800",
            CHUNK="1200",
            KEEP="450",
        )
    lines = (d / "basis.log").read_text().splitlines()
    for x in lines:
        if x.startswith(
            (
                "solution ",
                "identity ",
                "FFE to",
                "FFF to",
                "stable route",
                "other quadratic",
                "images ",
                "last dual",
                "HGG cycles",
            )
        ):
            print(x)
    assert "stable route 91" in lines
    assert "identity HGF cosets 3 checked boundary columns 57431" in lines
    assert "identity HFF cosets 1 checked boundary columns 37628" in lines
    (v,) = [list(map(int, s.split()[1:])) for s in lines if s.startswith("images ")]
    M = matrix(4, 7, v, 251)
    A = matrix(
        [[v[7 * i + j] for j in (0, 2, 6)] + [int(i == 0)] for i in range(4)], 251
    )
    assert M.rank() == 3 and int(A.det()) == 85
    assert list(map(int, A.inv().tolist()[-1])) == [1, 88, 162, 188]
    assert not any(map(int, (A.inv() * M).tolist()[-1]))
    print("determinant 85, last row kills all 7 columns")
    for key in ("HGG.cycles", "HGG.dual"):
        f = d / key
        assert f.read_bytes() == gzip.decompress(
            (HERE / "data" / (key + ".gz")).read_bytes()
        )
        print(key, sha(f))


def run(control):
    prior = history()
    with TemporaryDirectory() as tmp:
        w = Path(tmp).resolve()
        with redirect_stdout(sys.stderr):
            build(w)
        d = w / "251"
        d.mkdir()
        signed_table(d / "table")
        diagonal(w, prior, control)
        verify_basis(w, d)
        signed(w, d)
        print("HGG sign -1 at 13 letters: total 4, translations 2, proper 3, new 1")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--compare",
        action="store_true",
        help="compare contracted relations with explicit arrays on small diagrams",
    )
    run(parser.parse_args().compare)
