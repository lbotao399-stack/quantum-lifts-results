"""Test the unrestricted horizontal predecessors in the rational chart."""

from pathlib import Path
from tempfile import TemporaryDirectory
import os
import sys

HERE = Path(__file__).resolve().parent
LINE = HERE.parents[1] / "mixed/line"
sys.path.insert(0, str(LINE))
import chart  # noqa: E402
from basis import load, find, piv, take, stack, ker  # noqa: E402


def check():
    free = load("r7/FECB-14")
    diagonal = load("r4/FECB-14")
    tests = load(LINE / "projection.txt") * chart.rows() * load("r7/FECB.all")
    start = 0
    selection = []
    parents = []
    for line in Path("source/FECB-14").read_text().splitlines():
        name, length, kind = line.split()
        n = len(find(name + "-" + length))
        if kind == "2":
            assert length == "12"
            selection.extend(range(start, start + n))
            parents.append(name)
        start += n
    assert start == free.ncols() == diagonal.ncols() == tests.ncols()
    assert len(parents) == 8
    print("parents", *parents)
    f, d, t = [take(m, selection) for m in (free, diagonal, tests)]
    # The rational kernel solve proves both the upper and lower free bound.
    k = ker(f)
    assert not d * k and not t * k
    ranks = f.ncols() - k.ncols(), len(piv(d)), len(piv(stack(d, t)))
    assert ranks == (305, d.nrows(), d.nrows() + t.nrows()) == (305, 189, 191)
    print("columns", len(selection), "ranks", *ranks)


if __name__ == "__main__":
    old = Path.cwd()
    with TemporaryDirectory() as tmp:
        try:
            os.chdir(tmp)
            chart.construct()
            chart.check()
            check()
        finally:
            os.chdir(old)
