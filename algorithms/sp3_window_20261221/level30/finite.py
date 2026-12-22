"""Full finite upper tests and independent commuting-plane lower tests."""

from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import os, sys, shutil, subprocess

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[1]
FRONT = ALG / "frontier_20261220"
PATHS = ALG / "adjoint_paths_20261222"
PAIR = ALG / "so7_sp3_window_20261221"
CXX = os.environ.get("CXX", "c++")
LIB = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
env = dict(
    os.environ,
    ROOTS="C3",
    CACHE_MIB="5500",
    VECLIB_MAXIMUM_THREADS="2",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)
for k in "PYTHONPATH PYTHONOPTIMIZE CHECK DETAIL SPILL STREAM".split():
    env.pop(k, None)


def invoke(d, cmd, **kw):
    return subprocess.run(
        list(map(str, cmd)), cwd=d, env=env, text=True, check=True, **kw
    )


def build(d, name, files):
    invoke(
        d, [CXX, "-std=c++20", "-O3", "-I", d, "-I", FRONT, *files, *LIB, "-o", name]
    )


base = [FRONT / (k + ".cpp") for k in "field tail differential products slots".split()]


def diagonal(d):
    s = (
        (PAIR / "weyl.py")
        .read_text()
        .replace(
            "Path(__file__).resolve().parent.parent", "Path(" + repr(str(ALG)) + ")"
        )
    )
    s = (
        s[: s.index("    from compare import SP")]
        + """    c.LIMIT["A"]=30
    make(list(c.diagrams("A")),int(sys.argv[1]))
"""
    )
    (d / "plane.py").write_text(s)
    build(
        d,
        "plane",
        [PAIR / "diagonal.cpp", FRONT / "prefix.cpp", FRONT / "rank.cpp", *base],
    )
    for p in ("251", "239"):
        with (d / "input").open("w") as f:
            invoke(d, [sys.executable, "-B", "plane.py", p], stdout=f)
        report = invoke(d, ["./plane", "input"], stdout=subprocess.PIPE).stdout.encode()
        assert report == (HERE / "data/cartan.txt").read_bytes()
        print("commuting", p, len(report.splitlines()), sha256(report).hexdigest())


def finite(d):
    shutil.copyfile(FRONT / "prefix.cpp", d / "bounded.cpp")
    invoke(
        d,
        ["patch", "-s", "-p0", "-i", ALG / "su4_window_20261221/level30/bounded.patch"],
    )
    for name in ["rank.cpp", "rank.hpp", "census.hpp"]:
        shutil.copyfile(FRONT / name, d / name)
    for source, stop in [
        ("frames.patch", "results.py"),
        ("level32/stripes.patch", "native_counts.py"),
    ]:
        patch = (ALG / "sp2_window_20261221" / source).read_text()
        invoke(
            d,
            ["patch", "-s", "-p0"],
            input=patch[patch.index("--- rank.cpp") : patch.index("--- " + stop)],
        )
    for name in ["bounded.cpp", "rank.cpp", "rank.hpp", "census.hpp"]:
        print(sha256((d / name).read_bytes()).hexdigest(), name)
    build(d, "check", [HERE / "direct.cpp", "bounded.cpp", "rank.cpp", *base])
    result = []
    for p in ("251", "239"):
        env["PRIME"] = p
        table = d / ("input" + p)
        invoke(d, [sys.executable, "-Bu", PATHS / "table.py", 32, table])
        print(sha256(table.read_bytes()).hexdigest(), p)
        for s, y in [("CCCBB", 9), ("FCCB", 11), ("EDCB", 11)]:
            with TemporaryDirectory(dir=d) as tmp:
                v = invoke(
                    tmp, [d / "check", table, s, y], stdout=subprocess.PIPE
                ).stdout.splitlines()
            a = v[-2].split()
            assert a[:4] == ["probe", p, s, str(y)] and v[-1] == "pair " + a[7]
            assert int(a[4]) == sum(map(int, a[5:8]))
            result.append(" ".join(a[1:8]))
            print(result[-1])
    assert result == (HERE / "data/finite.txt").read_text().splitlines()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["finite"], ["diagonal"]):
        raise ValueError
    for test in [diagonal, finite]:
        if len(sys.argv) == 1 or sys.argv[1] == test.__name__:
            with TemporaryDirectory() as d:
                test(Path(d).resolve())
