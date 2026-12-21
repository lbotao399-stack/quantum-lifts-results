"""Rebuild the common diagonal ranks on W(B3) = W(C3) with two frames."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import sys
from compare import ROOT

WIN = ROOT.parent / "su3_window_20261221"
sys.path.insert(0, str(WIN))
from replay import BASE, CXX, LIB, call, PY

OBJECTS = ("field", "slots", "prefix", "tail", "products", "rank", "differential")


def rebuild(work):
    files = [
        ROOT / "weyl.py",
        ROOT / "diagonal.cpp",
        ROOT / "compare.py",
        WIN / "s4.py",
        WIN / "replay.py",
        WIN.parent / "su_windows_20261220/characters.py",
    ]
    files += [BASE / (s + ".cpp") for s in OBJECTS]
    files += [BASE / (s + ".hpp") for s in ("field", "paths", "tail", "rank")]
    for f in files:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(BASE.parent))
    flags = [CXX, "-std=c++17", "-O3", "-I", BASE]
    for s in OBJECTS:
        call(work, [*flags, "-c", BASE / (s + ".cpp"), "-o", s + ".o"])
    call(
        work,
        [
            *flags,
            ROOT / "diagonal.cpp",
            *[s + ".o" for s in OBJECTS],
            *LIB,
            "-o",
            "planes",
        ],
    )
    reference = (ROOT / "data/cartan.txt").read_bytes()
    for p in ("251", "239"):
        call(work, [*PY, ROOT / "weyl.py", p], out="input")
        call(work, ["./planes", "input"], out="rows")
        r = (work / "rows").read_bytes()
        assert r == reference
        print(p, len(r.splitlines()), sha256(r).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as d:
        rebuild(Path(d))
