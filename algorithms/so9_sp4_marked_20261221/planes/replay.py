"""Rebuild the lower bounds on common leading relations over both residue fields."""

from hashlib import sha256
from pathlib import Path
import os
import sys
from tempfile import TemporaryDirectory
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
FRONT = ROOT / "frontier_20261220"
LIB = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
CXX = os.environ.get("CXX", "c++")
SOURCES = [
    FRONT / (s + ".cpp")
    for s in ("field", "prefix", "tail", "products", "rank", "differential")
]


def run(work):
    for f in [
        *sorted(HERE.glob("*.cpp")),
        *sorted(HERE.glob("*.py")),
        *SOURCES,
        FRONT / "slots.cpp",
        *(FRONT / (s + ".hpp") for s in ("field", "paths", "tail", "rank")),
        HERE.parent / "ideal/identities.py",
        ROOT / "su_windows_20261220/characters.py",
        ROOT / "so9_sp4_window_20261221/weyl.py",
        ROOT / "sp4_33_20261221/data/sp4.json.gz",
        ROOT / "sp4_33_20261221/data/cartan.txt",
        ROOT / "so9_sp4_33_20261221/data/comparison.csv",
        ROOT / "so9_sp4_33_20261221/data/marked-shifts.csv",
    ]:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(ROOT))
    subprocess.run(
        [
            CXX,
            "-std=c++20",
            "-O3",
            "-I",
            FRONT,
            HERE / "planes.cpp",
            *SOURCES,
            *LIB,
            "-o",
            "planes",
        ],
        cwd=work,
        check=True,
    )
    for d in ("source", "pick", "r7", "r4"):
        (work / d).mkdir()
    for p in ("251", "239"):
        print("field", p)
        for w in ("7", "4"):
            with (work / ("w" + w)).open("w") as f:
                subprocess.run(
                    [sys.executable, "-B", HERE / "assembly.py", w, p],
                    cwd=work,
                    check=True,
                    stdout=f,
                )
            for tag in ("w", "pow"):
                print(tag, w, sha256((work / (tag + w)).read_bytes()).hexdigest())
            with (work / ("l" + w)).open("w") as f:
                subprocess.run(
                    [work / "planes", "../w" + w],
                    cwd=work / ("r" + w),
                    check=True,
                    stdout=f,
                )
        subprocess.run(
            [sys.executable, "-B", HERE / "span.py", p], cwd=work, check=True
        )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    with TemporaryDirectory() as d:
        run(Path(d))
