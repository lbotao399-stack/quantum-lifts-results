"""A rational two-dimensional quotient with a fixed set of 69 trace tests."""

from pathlib import Path
from tempfile import TemporaryDirectory
import os
import sys
import shutil
from frame import FRAME
from engine import HERE, H, IDEAL, replace

sys.path.insert(0, str(H / "exact"))
import build as rational  # noqa: E402
from basis import load, write, cat, ker, piv, find, take, factor, Q  # noqa: E402


def construct():
    rational.base()
    base = Path.cwd()
    Path("chart").mkdir()
    os.chdir("chart")
    rational.rbuild.adapt()
    for f in ["field.hpp", "den.hpp", "minor.py"]:
        shutil.copyfile(base / f, f)
    for f in ["assembly.py", "planes.cpp", "variation.cpp"]:
        shutil.copyfile(IDEAL.parent / "planes" / f, f)
    p = Path("rank.hpp")
    p.write_text("#pragma once\n" + p.read_text())
    rational.patch("planes.patch")
    p = Path("assembly.py")
    s = p.read_text()
    s = (
        s[: s.index("tags =")]
        + 'tags = ["FECB","GFA","FFB","FDD","GDC","GEB","GEAA","HDB"]'
        + s[s.index("\nseq = {p for t in tags") :]
    )
    p.write_text(s.replace("(3, 6)", "(4, 7)"))
    p = Path("planes.cpp")
    s = (
        p.read_text()
        .replace("unitary == 6", "unitary == 7")
        .replace("unitary != 6", "unitary != 7")
    )
    s = s.replace(
        "if (y == 12 && d == 14)", "if ((y == 12 && d == 14) || (y == 14 && d == 16))"
    ).replace("if (k != 10 || degree(s) != 11", "if (k != y-2 || degree(s) != d-3")
    s = s.replace(
        'y == 12 && (serial(t) == "FCCB" || serial(t) == "EDCB")',
        'y == 14 && serial(t) == "FECB"',
    )
    s = s.replace(
        "    int n = degree(t);",
        '    if(!inside(t,decode("FECB")) && len(t)>1)continue;\n    int n = degree(t);',
    ).replace("y <= 12;", "y <= 14;")
    p.write_text(s)
    shutil.copyfile(H / "exact/probe.hpp", "probe.hpp")
    replace(
        Path.cwd(),
        "probe.hpp",
        [
            ('t != "DCCB"', 't != "FCCB"'),
            ('decode("DCCB")', 'decode("FCCB")'),
            ("auto space = q.spaces(10);", "auto space = q.spaces(12);"),
            ("auto d = p.spaces(12);", "auto d = p.spaces(14);"),
            ("multiply(q, p, 10, 2,", "multiply(q, p, 12, 2,"),
        ],
    )
    shutil.copyfile(HERE / "paths.txt", "FECB.in")
    Path("FCCB.in").write_text("")
    rational.compile("planes")
    for key in ("source", "pick", "r7", "r4"):
        Path(key).mkdir()
    for k in ("7", "4"):
        with open("w" + k, "w") as f:
            rational.run(
                sys.executable, "-B", "assembly.py", k, 0, rational.ALG, stdout=f
            )
        with open("l" + k, "w") as f:
            rational.run("../planes", "../w" + k, cwd="r" + k, stdout=f)


def rows():
    Z = load("r7/FECB.phi")
    for i, (s, n, t, x) in enumerate(
        map(str.split, Path("r7/FECB.meta").read_text().splitlines())
    ):
        a = factor(s, int(n)) * int(x)
        b = Q(a.numerator, a.denominator)
        for j in range(Z.ncols()):
            if Z[i, j]:
                Z[i, j] *= b
    return Z


def check():
    B = load("r7/FECB-14")
    A = load("r7/FECB.all")
    R = load("r4/FECB-14")
    picks = find("FECB-14")
    P = rows()
    assert (
        A.nrows(),
        A.ncols(),
        B.nrows(),
        R.nrows(),
        P.nrows(),
        P.ncols(),
        len(picks),
    ) == (911, 1452, 322, 189, 69, 911, 322)
    D = P * A
    U = P * load("r7/FECB.cup")
    Z = ker(take(R, picks))
    assert Z.ncols() == 133
    start = 0
    s = []
    raw = []
    for line in Path("source/FECB-14").read_text().splitlines():
        tag, n, _ = line.split()
        tag += "-" + n
        parent = find(tag)
        T = load("r4/" + tag)
        K = ker(take(T, parent))
        cols = range(start, start + len(parent))
        assert not take(R, cols) * K
        if K.ncols():
            s.append(take(D, cols) * K)
            raw.append(take(B, cols) * K)
        start += len(parent)
    assert start == A.ncols()
    all_relations = cat(*raw)
    assert len(piv(all_relations)) == 131
    # Discard also the products by any input cochain in the commuting symbol.
    mat = cat(*s, U)
    ann = ker(mat.transpose()).transpose()
    assert not ann * mat
    edge = ann * take(D, picks) * Z
    assert ann.nrows() == 2 and piv(edge) == [51, 73]
    z = take(Z, piv(edge))
    assert (
        not take(R, picks) * z
        and len(piv(cat(all_relations, take(B, picks) * z))) == 133
    )
    write("ann", ann)
    write("z", z)
    assert load(HERE / "projection.txt") == ann
    assert load(HERE / "basis.txt") == z
    print("rational chart 322 189 133 131 2")
    print("symbol", mat.nrows(), mat.ncols(), 69 - ann.nrows())
    print("two columns")
    assert take(edge, piv(edge)) == FRAME
    print(FRAME)


if __name__ == "__main__":
    base = Path.cwd()
    with TemporaryDirectory() as tmp:
        try:
            os.chdir(tmp)
            construct()
            check()
        finally:
            os.chdir(base)
