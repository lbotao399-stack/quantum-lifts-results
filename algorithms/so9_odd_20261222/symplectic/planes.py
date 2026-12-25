"""Run the two four-plane computations on the complete Taylor set at j <= 34."""

from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import sys

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parents[1] / "so9_sp4_window_20261221"
sys.path.insert(0, str(BASE))
import weyl
from diagonal import LIB, CXX, OBJECTS, call, BASE as FRONT


def check(work):
    weyl.c.LIMIT["C4"] = 34
    diagrams = set(weyl.c.diagrams("C4"))
    assert len(diagrams) == 692
    flags = [CXX, "-std=c++17", "-O3", "-I", FRONT]
    for f in [
        Path(__file__).resolve(),
        BASE / "weyl.py",
        BASE / "diagonal.cpp",
        BASE / "diagonal.py",
        BASE.parent / "su_windows_20261220/characters.py",
        BASE.parent / "su3_window_20261221/replay.py",
        *[FRONT / (s + ".cpp") for s in OBJECTS],
        *[FRONT / (s + ".hpp") for s in ("field", "paths", "tail", "rank")],
    ]:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(BASE.parent))
    for s in OBJECTS:
        call(work, [*flags, "-c", FRONT / (s + ".cpp"), "-o", s + ".o"])
    call(
        work,
        [
            *flags,
            BASE / "diagonal.cpp",
            *[s + ".o" for s in OBJECTS],
            *LIB,
            "-o",
            "planes",
        ],
    )
    ref = (ROOT / "cartan.txt").read_bytes()
    assert len(ref.splitlines()) == 2218 and b"FECB 14 270 189" in ref.splitlines()
    for p in (251, 239):
        with (work / "input").open("w") as f, redirect_stdout(f):
            weyl.make(diagrams, p)
        call(work, ["./planes", "input"], out="rows")
        rows = (work / "rows").read_bytes()
        assert rows == ref
        print(p, len(rows.splitlines()), sha256(rows).hexdigest(), "FECB 14 270 189")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise ValueError("run with assertions and no arguments")
    with TemporaryDirectory() as d:
        check(Path(d))
