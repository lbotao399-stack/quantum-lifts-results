"""Common liftable reductions, using the earlier quartic-current construction."""

from hashlib import sha256
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ALG = HERE.parent
BASE = ALG / "so9_sp4_marked_20261221/planes"
PAIR = ALG / "so9_sp4_33_20261221/data"
sys.path.insert(0, str(BASE))
import replay


def replace(s, a, b):
    assert s.count(a) == 1, a
    return s.replace(a, b)


def sources(work):
    for f in (
        Path(__file__),
        *sorted(BASE.glob("*.cpp")),
        *sorted(BASE.glob("*.py")),
        *replay.SOURCES,
        replay.FRONT / "slots.cpp",
        *(replay.FRONT / (f + ".hpp") for f in ("field", "paths", "tail", "rank")),
        BASE.parent / "ideal/identities.py",
        ALG / "su_windows_20261220/characters.py",
        ALG / "so9_sp4_window_20261221/weyl.py",
        HERE / "symplectic/data/sp4.json.gz",
        HERE / "symplectic/cartan.txt",
        PAIR / "comparison.csv",
        PAIR / "marked-shifts.csv",
    ):
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(ALG))
    a = (BASE / "assembly.py").read_text()
    a = a[: a.index("tags = ")] + 'tags=["FECB","GFD"]\n' + a[a.index("seq = {p for") :]
    parent = "Path(__file__).resolve().parents[2]"
    (work / "assembly.py").write_text(replace(a, parent, "Path(sys.argv.pop(1))"))
    s = (BASE / "planes.cpp").read_text()
    (work / "planes.cpp").write_text(replace(s, "n - y <= 2", "n - y <= (y<=12?4:3)"))
    s = (BASE / "span.py").read_text().split("if __name__")[0]
    s = replace(s, parent, "Path(sys.argv.pop(1))")
    s = replace(s, '"sp4_33_20261221"', '"so9_odd_20261222/symplectic"')
    s = replace(s, 's / "cartan.txt"', 's.parent / "cartan.txt"')
    # Neither new kernel is initialized with any diagonal relation.
    s = replace(
        s,
        "if t not in shifts and n == q and a in upper:",
        """if t in ("FECB-14","GFD-14"):
            assert k==(322 if t=="FECB-14" else 403)
            assert n==(133 if t=="FECB-14" else 101)
            q=k-(191 if t=="FECB-14" else 303)
        elif t not in shifts and n == q and a in upper:""",
    )
    s += """\nr=build()
assert r["FECB-14"].ncols()==131 and r["GFD-14"].ncols()==100
"""
    (work / "test.py").write_text(s)


def call(work, *a, stdout=None):
    subprocess.run(a, cwd=work, check=True, stdout=stdout)


def run(work):
    sources(work)
    call(
        work,
        replay.CXX,
        "-std=c++20",
        "-O3",
        "-I",
        replay.FRONT,
        "-I",
        BASE,
        "planes.cpp",
        *replay.SOURCES,
        *replay.LIB,
        "-o",
        "planes",
    )
    for p in ("251", "239"):
        with TemporaryDirectory(dir=work) as d:
            w = Path(d)
            for folder in ("r7", "r4", "pick", "source"):
                (w / folder).mkdir()
            for n in ("7", "4"):
                f = w / ("w" + n)
                with f.open("w") as o:
                    call(
                        w,
                        sys.executable,
                        "-B",
                        work / "assembly.py",
                        ALG,
                        n,
                        p,
                        stdout=o,
                    )
                with (w / ("l" + n)).open("w") as o:
                    call(w / ("r" + n), work / "planes", "../w" + n, stdout=o)
                print(p, n, "planes", sha256(f.read_bytes()).hexdigest(), flush=True)
            call(w, sys.executable, "-B", work / "test.py", ALG, p)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise ValueError("run without options and enable assertions")
    with TemporaryDirectory(suffix=".nosync") as d:
        run(Path(d))
