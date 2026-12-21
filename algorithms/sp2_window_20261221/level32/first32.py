"""Full projected first map on FEE and the two translated columns."""

from tempfile import TemporaryDirectory
from hashlib import sha256
from pathlib import Path

from rebuild import HERE, run, prepare
import first


def check(work):
    prepare(work)
    first.casimirs(work)
    for path in (
        HERE / "first32.py",
        HERE / "first32.cpp",
        run.HERE / "boundary/pair.hpp",
        run.HERE / "first.py",
    ):
        print(sha256(path.read_bytes()).hexdigest(), path.relative_to(run.HERE.parent))
    run.call(
        work,
        run.CXX,
        "-std=c++17",
        "-Wall",
        "-O3",
        "-I",
        work,
        "-I",
        run.F,
        HERE / "first32.cpp",
        "prefix.cpp",
        "rank.cpp",
        *[f for f in run.LINK if f.name != "slots.cpp"],
        *run.LIB,
        "-o",
        "first32",
    )
    for p in ("251", "239"):
        tab = work / ("s" + p)
        run.call(work, *run.PY, "tables.py", "Sp2", "36", p, "0", tab)
        print(
            p,
            sha256(tab.read_bytes()).hexdigest(),
            "Casimirs",
            sha256((work / "cas").read_bytes()).hexdigest(),
        )
        with TemporaryDirectory(dir=work) as tmp:
            run.call(tmp, work / "first32", tab, work / "cas")
    print("BOTH LEVEL-32 FIRST MAPS AND TRANSLATIONS PASSED")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as tmp:
        check(Path(tmp).resolve())
