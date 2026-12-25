"""Rebuild both rank-two Ward maps, the parities, and the ordered second term."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import run, first
from coefficients import check


def build(work):
    for f in [
        HERE / name
        for name in (
            "verify.py",
            "coefficients.py",
            "lower.cpp",
            "second.cpp",
            "pair.hpp",
            "triple.hpp",
        )
    ] + [run.HERE / "first.py", run.G / "checks/components.py"]:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(run.HERE.parent))
    check()
    run.stage(work)
    first.casimirs(work)
    flags = [run.CXX, "-std=c++20", "-Wall", "-O3", "-I", work, "-I", run.F]
    link = [
        work / "rank.cpp",
        work / "prefix.cpp",
        *(f for f in run.LINK if f.name != "slots.cpp"),
    ]
    for f in link:
        run.call(work, *flags, "-c", f)
    obj = [f.stem + ".o" for f in link]
    for name in ("lower", "second"):
        run.call(
            work,
            *flags,
            HERE / (name + ".cpp"),
            *obj,
            *([run.F / "slots.cpp"] if name == "lower" else []),
            *run.LIB,
            "-o",
            name,
        )
    for p in ("251", "239"):
        table = work / ("s" + p)
        run.call(work, *run.PY, "tables.py", "Sp2", "36", p, "0", table)
        print(
            p,
            sha256(table.read_bytes()).hexdigest(),
            "Casimirs",
            sha256((work / "cas").read_bytes()).hexdigest(),
        )
        with TemporaryDirectory(dir=work) as tmp:
            run.call(tmp, work / "lower", table)
            run.call(tmp, work / "second", table, work / "cas")
    print("LOWERINGS, HARMONIC PARITIES AND THREE-INPUT COEFFICIENT PASSED")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as d:
        build(Path(d).resolve())
