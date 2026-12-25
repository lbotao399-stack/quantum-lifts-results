"""Check the four-plane lower bounds without using symplectic cohomology."""

from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import json
import sys

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent / "so9_sp4_window_20261221"
sys.path.insert(0, str(BASE))
import weyl  # noqa: E402
from compare import SO  # noqa: E402
from diagonal import LIB, CXX, OBJECTS, call, BASE as FRONT  # noqa: E402


def verify(work):
    diagrams = {
        tuple(x["t"])
        for x in json.load(gzip.open(SO / "data/so9.json.gz"))
        if 2 * sum(x["t"]) + sum(x["t"][3:]) <= 33
    }
    assert len(diagrams) == 600
    flags = [CXX, "-std=c++17", "-O3", "-I", FRONT]
    for f in [
        Path(__file__).resolve(),
        BASE / "weyl.py",
        BASE / "diagonal.cpp",
        BASE / "diagonal.py",
        SO / "data/so9.json.gz",
        *[FRONT / (s + ".cpp") for s in OBJECTS],
    ]:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(ROOT.parent))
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
    ref = (ROOT / "data/cartan.txt").read_bytes()
    assert len(ref.splitlines()) == 1877
    for p in (251, 239):
        with (work / "in").open("w") as f, redirect_stdout(f):
            weyl.make(diagrams, p)
        call(work, ["./planes", "in"], out="rows")
        actual = (work / "rows").read_bytes()
        assert actual == ref
        print(p, len(actual.splitlines()), sha256(actual).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    with TemporaryDirectory() as d:
        verify(Path(d))
