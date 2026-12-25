"""Regenerate the signed bounds and all Cartan tests from finite-colour input."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import os
import platform
import resource
import subprocess
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "frontier_20261220"
PY = [sys.executable, "-B", "-u"]
ENV = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="2",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    PYTHONDONTWRITEBYTECODE="1",
    PYTHONHASHSEED="0",
)
for key in [
    "CHECK",
    "TIMINGS",
    "VERBOSE",
    "PYTHONOPTIMIZE",
    "DETAIL",
    "PROFILE",
    "PYTHONPATH",
    "ALLROWS",
    "G2_WORK",
]:
    ENV.pop(key, None)
CXX = os.environ.get("CXX", "c++")
LIB = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]


def call(path, cmd, out=None, **opts):
    def invoke(stream):
        subprocess.run(
            list(map(str, cmd)),
            check=True,
            cwd=path,
            env=dict(ENV, **opts),
            stdout=stream,
        )

    if out:
        with (path / out).open("wb") as f:
            invoke(f)
    else:
        invoke(None)
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    print(
        Path(cmd[0]).name,
        Path(cmd[1]).name,
        "cumulative CPU",
        round(r.ru_utime + r.ru_stime, 3),
        "maxrss",
        r.ru_maxrss,
        flush=True,
    )


def shapes(file, level):
    data = file.read_text().splitlines()
    n = int(data[data.index("-1") + 1])
    result = {}
    for line in data[-n:]:
        v = list(map(int, line.split()))
        t = v[1 : 1 + v[0]]
        if 2 * sum(t) + sum(t[3:]) == level:
            name = "".join(chr(x + 64) for x in t)
            assert name not in result
            result[name] = max(v[-2 * (sum(t) + 1) :])
    return sorted(result, key=lambda s: (result[s], s))


def compile_tools(work):
    print(platform.system(), platform.machine(), platform.python_version(), flush=True)
    print(
        subprocess.check_output([CXX, "--version"], text=True).splitlines()[0],
        flush=True,
    )
    common = "slots prefix tail".split()
    for u in ["solve", "flow", *common, "products", "generated", "rank", "cartan"]:
        f = (HERE if u in ("flow", "solve") else BASE) / (u + ".cpp")
        call(work, [CXX, "-std=c++17", "-O3", "-Wall", "-c", f, "-o", u + ".o"])
    objects = [s + ".o" for s in ["solve", "flow", *common]]
    call(work, [CXX, *objects, *LIB, "-o", "bounds"])
    # flow.o includes the split implementation, so use the original
    # differential translation unit separately in the Cartan executable.
    call(
        work,
        [
            CXX,
            "-std=c++17",
            "-O3",
            BASE / "differential.cpp",
            "solve.o",
            *objects[2:],
            "products.o",
            "generated.o",
            "rank.o",
            "cartan.o",
            *LIB,
            "-o",
            "cartan",
        ],
    )


def rank(work, cap, prime):
    d = work / str(prime)
    d.mkdir()
    call(d, [*PY, BASE / "tables.py", "SU3", cap, prime, 1, "table"])
    group = shapes(d / "table", cap)
    print("signed ranks", len(group), prime, flush=True)
    call(d, [work / "bounds", "table", "DDD", "GDD", "FDCA"], "controls", CHECK="1")
    call(d, [work / "bounds", "table", *group], "ranks")
    print(
        "rows",
        sum(line.startswith("row ") for line in (d / "ranks").read_text().splitlines()),
        flush=True,
    )


def cartan(work, cap):
    d = work / "cart"
    d.mkdir()
    # Include the lower shapes as some are maximal for the previous level.
    shapes_all = []
    for line in readrows(work / "251" / "table"):
        t = line[: line[0] + 1]
        if t[0]:
            shapes_all.append("".join(chr(x + 64) for x in t[1:]))
    call(d, [*PY, BASE / "cartan.py", "table", *shapes_all])
    call(d, [work / "cartan", "table"], "log")
    print("Cartan rows", len((d / "routes").read_text().splitlines()), flush=True)


def readrows(f):
    lines = f.read_text().splitlines()
    n = int(lines[lines.index("-1") + 1])
    for line in lines[-n:]:
        yield list(map(int, line.split()))


def pins():
    paths = [
        *HERE.glob("*.cpp"),
        *HERE.glob("*.py"),
        *BASE.glob("*.cpp"),
        *BASE.glob("*.hpp"),
        *BASE.glob("*.py"),
        *(BASE / "data").glob("su3-32*"),
    ]
    paths.extend(
        HERE.parent / "su_windows_20261220" / s
        for s in (
            "characters.py",
            "review.py",
            "colour.py",
            "data/su3.csv.gz",
            "data/su4.csv.gz",
            "data/su4.json.gz",
        )
    )
    for p in sorted(paths):
        print(
            sha256(p.read_bytes()).hexdigest(), p.relative_to(HERE.parent), flush=True
        )


def four(work):
    d = work / "four"
    d.mkdir(exist_ok=True)
    call(
        work,
        [
            CXX,
            "-std=c++17",
            "-O3",
            "-Wall",
            HERE / "s4.cpp",
            BASE / "differential.cpp",
            *(s + ".o" for s in "solve slots prefix tail products rank".split()),
            *LIB,
            "-o",
            d / "columns",
        ],
    )
    call(d, [*PY, HERE / "s4.py", "table"])
    call(d, [d / "columns", "table"], "check")


def finish(work, cap, write):
    four(work)
    for f in ["window.py", "physical.py"]:
        call(work, [*PY, HERE / f, work, cap, *(["--write"] if write else [])])


def run(work, cap, write):
    compile_tools(work)
    rank(work, cap, 251)
    cartan(work, cap)
    rank(work, cap, 239)
    finish(work, cap, write)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    pins()
    with TemporaryDirectory() as tmp:
        run(Path(tmp), 33, "--write" in sys.argv)
