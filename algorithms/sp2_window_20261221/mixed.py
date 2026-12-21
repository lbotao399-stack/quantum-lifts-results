"""Quadratic multiplication on the entire CCCAA source and a Cartan zero."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import run


def check(work):
    run.stage(work)
    src = run.HERE / "mixed.cpp"
    print(sha256(src.read_bytes()).hexdigest(), src.name)
    print(sha256(Path(__file__).read_bytes()).hexdigest(), "mixed.py")
    run.call(
        work,
        run.CXX,
        "-std=c++17",
        "-O3",
        "-Wall",
        "-I",
        work,
        "-I",
        run.F,
        src,
        "prefix.cpp",
        "rank.cpp",
        *run.LINK,
        *run.LIB,
        "-o",
        "mixed",
    )
    for p in ("251", "239"):
        tab = work / ("s" + p)
        run.call(work, *run.PY, "tables.py", "Sp2", "36", p, "0", tab)
        print(p, sha256(tab.read_bytes()).hexdigest())
        with TemporaryDirectory(dir=work) as tmp:
            run.call(tmp, work / "mixed", tab)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as temp:
        check(Path(temp).resolve())
