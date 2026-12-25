"""Rank of all quadratic multiples and the residual vertical strips at twelve letters."""

from pathlib import Path
from tempfile import TemporaryDirectory
import os
import sys
import shutil
import hashlib
from compare import ROOT, SP, diagram, code, shape

SOURCE = ROOT.parent / "sp3_window_20261221"
sys.path.insert(0, str(SOURCE))
from run import process, prepare, FRONT, OLD  # noqa: E402

origins = "DDD FBBB FDB EDCA FCBB FDC".split()
targets = "DDD EDD DDDA FDD FCCB EED EDDA DDDAA GDD FED FDDA EEE EEDA EDC EDBA ECBB FCBA".split()
nodes = sorted(set(map(shape, origins + targets)), key=lambda t: (sum(t), t))


def contains(t, s):
    return len(t) >= len(s) and all(x >= y for x, y in zip(t, s))


def vertical(s, t):
    return contains(t, s) and all(x - y <= 1 for x, y in zip(t, s + (0,) * len(t)))


def horizontal(s, t):
    return contains(t, s) and all(x >= y for x, y in zip(s + (0,) * len(t), t[1:]))


def hook(s, t):
    # Pieri for (2) times a column, subtract the complementary hook.
    q = sum(t) - sum(s) - 2
    n = 0
    for i in reversed(range(q + 1)):
        n = (
            sum(
                1
                for r in subsets
                if sum(r) == sum(s) + q - i and vertical(s, r) and horizontal(r, t)
            )
            - n
        )
    return n


def tensor(t):
    return sum(
        sp[s]["ideal_H"][10] * hook(s, t)
        for s in subsets
        if 10 <= sum(s) <= sum(t) - 2 and contains(t, s)
    )


def build():
    prepare()
    shutil.copyfile(OLD / "delete.hpp", "full_delete.hpp")
    s = (SOURCE / "source.cpp").read_text()
    assert s.count("degree(t.s) - 9") == 1
    Path("source.cpp").write_text(s.replace("degree(t.s) - 9", "degree(t.s) - 11"))
    shutil.copyfile(ROOT / "deletion.cpp", "deletion.cpp")
    for f in sorted(
        list(Path.cwd().glob("*"))
        + [FRONT / "field.cpp", SOURCE / "scalar.py", SOURCE / "prepare.py"]
    ):
        print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name)
    flags = [os.environ.get("CXX", "c++"), "-std=c++20", "-O3", "-I", FRONT]
    libs = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
    process([*flags, "-c", FRONT / "field.cpp", "-o", "field.o"])
    for name in ("source", "deletion"):
        process([*flags, name + ".cpp", "field.o", "-lz", *libs, "-o", name])


def check(p):
    Path("scalar.tab").write_text(
        process([sys.executable, "-B", SOURCE / "scalar.py", p, 14])
    )
    inputs = [code(t) for t in sorted(subsets) if sum(t) >= 10]
    process(["./source", "scalar.tab", 1, 5, "part" + p, *inputs])
    out = process(["./deletion", "scalar.tab", "part" + p, *map(code, nodes)])
    assert len(out.splitlines()) == len(nodes)
    for t, line in zip(nodes, out.splitlines(), strict=True):
        tag, word, s, h, n, r = line.split()
        assert (tag, word, s) == (p, "deletion", code(t))
        h, n, r = map(int, (h, n, r))
        y = sum(t) - 12
        row = sp[t]
        ck = row["checks"]
        assert not ck["cross"].get(str(y - 1), 0)
        assert ck["one"][str(y)][-1] == h
        assert not ck["two"].get(str(y - 2), [0])[-1]
        assert row["ideal_H"][12] == row["stable"][12] - row["stable_image"][12]
        v = [a for a in origins if vertical(shape(a), t)]
        assert h - r == len(v)
        if s in origins:
            assert row["ideal_H"][12] - tensor(t) + int(s == "EDCA") == len(v)
        print(
            p, s, row["ideal_H"][12], tensor(t), h, n, r, *([",".join(v)] if v else [])
        )
    for label in ("DDCA", "ECCA", "FCC"):
        assert not sp[shape(label)]["ideal_H"][12]
    t = shape("DDCA")
    assert tensor(t) == 1 and sp[t]["ideal_H"][12] == 0
    assert vertical(t, shape("EDCA"))
    assert not any(
        vertical(shape(a), shape("EDCA"))
        for a in origins
        if len(a) == 3 and sum(shape(a)) == 12
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError
    sp = diagram(SP, "sp4")
    subsets = [s for s in sp if any(contains(t, s) for t in nodes)]
    with TemporaryDirectory() as wd:
        os.chdir(wd)
        build()
        check("251")
        check("239")
