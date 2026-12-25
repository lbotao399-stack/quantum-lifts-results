"""Test products of the two first images against the full nine-colour relations."""

from pathlib import Path
from tempfile import TemporaryDirectory
import importlib.util
import os
import hashlib
import json
import shutil
import gzip

ROOT = Path(__file__).resolve().parent
SO = ROOT.parent / "so9_window_20261221"
spec = importlib.util.spec_from_file_location("nine", SO / "run.py")
nine = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nine)


def inputs():
    for f in nine.SOURCES:
        shutil.copyfile(f, f.name)
    nine.call(["patch", "-s", "-p0", "-i", SO / "so9.patch"])
    shutil.copyfile(ROOT / "probes.cpp", "probes.cpp")
    for f in [
        "deform.hpp",
        "delete.hpp",
        "core.hpp",
        "probes.cpp",
        "scalar.hpp",
        "base.cpp",
        "local.py",
        "loop.py",
        "insert.py",
    ]:
        print(hashlib.sha256(Path(f).read_bytes()).hexdigest(), f)
    opts = [nine.CXX, "-O3", "-std=c++20", "-I", nine.FRONT]
    nine.call([*opts, "-c", nine.FRONT / "field.cpp", "-o", "field.o"])
    for f in ("base", "probes"):
        nine.call([*opts, f + ".cpp", "field.o", "-lz", *nine.BLAS, "-o", f])


def test(p):
    for f, tag in [("local", "rules"), ("loop", "loop"), ("insert", "in")]:
        nine.py(f + ".py", p, log=tag + p)
    tab = json.load(gzip.open(SO / "data/so9.json.gz"))
    seq = [
        nine.label(row["t"])
        for row in tab
        if sum(row["t"]) in (10, 12, 13, 14) and row["t"][0] <= 8
    ]
    nine.call(["./base", "rules" + p, "b" + p, *seq], log="base" + p, VERIFY="1")
    nine.call(["./probes", "rules" + p, "b" + p], log="test" + p)
    actual = Path("test" + p).read_text().splitlines()
    for line in actual:
        print(p, line.rstrip())
    assert len(actual) == 9
    assert [line.split()[1] for line in actual] == [
        "DDBB",
        "DBBBB",
        "EBBBA",
        "FBBB",
        "HBBB",
        "GBBBA",
        "GBBBA",
        "DDBBA",
        "EDBB",
    ]
    assert actual[0].endswith("DBBB 0 ") and actual[1].endswith("DBBB 1 BBBBB 1 ")
    assert all(v.endswith("DBBB 1 ") for v in actual[2:7])
    for line, n in zip(actual[7:], (3, 6), strict=True):
        assert line.endswith(f"restriction {n} increment 2 current 1")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as d:
        os.chdir(d)
        inputs()
        for p in ["251", "239"]:
            test(p)
        print("verified", nine.usage())
