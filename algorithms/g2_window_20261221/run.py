"""Recompute the exceptional first image with full finite colour relations."""

import argparse
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import json
import os
import platform
import resource
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "frontier_20261220"
FIELDS = (251, 239)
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
    "TIMINGS",
    "CHECK",
    "PYTHONOPTIMIZE",
    "PYTHONPATH",
    "G2_WORK",
    "WINDOW_COLOURS",
    "VERBOSE",
]:
    ENV.pop(key, None)
CXX = os.environ.get("CXX", "c++")
LIB = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
FILES = "census.cpp prefix.cpp audit.py native_counts.py results.py manifest.py relations.py".split()
DECISIVE = ("ECCAA", "DBBBAA", "EBBBB")


def call(d, cmd, log=None):
    def run(stream):
        subprocess.run(list(map(str, cmd)), env=ENV, cwd=d, check=True, stdout=stream)

    if log:
        with (d / log).open("wb") as f:
            run(f)
        print((d / log).read_text().splitlines()[-1], flush=True)
    else:
        run(None)


def prepare(d):
    for f in FILES:
        shutil.copyfile(BASE / f, d / f)
    shutil.copyfile(BASE / "data/g2-25.json.gz", d / "g2-25.json.gz")
    shutil.copyfile(HERE.parent / "su_windows_20261220/review.py", d / "review.py")
    shutil.copytree(HERE / "data", d / "data")
    call(d, ["patch", "-s", "-p0", "-i", HERE / "window.patch"])
    sys.path.insert(0, str(d))


def build(d):
    print(
        platform.system(),
        platform.machine(),
        platform.python_version(),
        subprocess.check_output([CXX, "--version"], text=True).splitlines()[0],
        flush=True,
    )
    shared = "field tail differential products rank prefix".split()
    for x in [*shared, "slots", "census", "generated", "maps", "arrow"]:
        source = (
            d if x in ("census", "prefix") else HERE if x in ("maps", "arrow") else BASE
        )
        call(
            d,
            [
                CXX,
                "-O3",
                "-Wall",
                "-std=c++17",
                "-I",
                BASE,
                "-c",
                source / (x + ".cpp"),
                "-o",
                x + ".o",
            ],
        )
    for exe, extra in [
        ("census", ["slots", "generated"]),
        ("maps", ["slots"]),
        ("arrow", []),
    ]:
        call(d, [CXX, *(x + ".o" for x in [exe, *shared, *extra]), *LIB, "-o", exe])


def casimirs(d):
    sys.path.insert(0, str(HERE.parent / "g2_d2_20261219"))
    import colour as b

    dist = {b.I: 0}
    for i in range(9):
        for u in list(dist):
            if dist[u] == i:
                for v, _ in b.step(u):
                    dist.setdefault(v, i + 1)
    nodes = sorted(dist, key=lambda x: (dist[x], x))
    assert len(nodes) == 74
    values = [2 * x * x + 6 * x * y + 6 * y * y + 10 * x + 18 * y for x, y in nodes]
    (d / "cas").write_text(" ".join(map(str, values)) + "\n")
    sys.path.pop(0)


def code(t):
    return "".join(chr(i + 64) for i in t)


def contains(t, s):
    return len(t) >= len(s) and all(i >= j for i, j in zip(t, s))


def check(d, p, full):
    table = json.loads(gzip.decompress((HERE / "data/g2-30.json.gz").read_bytes()))
    expected = {
        (code(r["t"]), y): r
        for r in table
        if full or any(contains(t, code(r["t"])) for t in DECISIVE)
        for y in range(len(r["H"]))
    }
    rows = [json.loads(x) for x in (d / "rows").read_text().splitlines()]
    with (d / "nodes").open("w") as f:
        for r in rows:
            t, y = code(r["t"]), r["Y"]
            v = expected.pop((t, y))
            assert r["sign"] == 1
            assert all(
                r[x] == v[z][y]
                for x, z in [
                    ("H", "H"),
                    ("C", "C"),
                    ("rank", "ranks"),
                    ("stable", "stable"),
                ]
            )
            proper = r["generated"] - int(
                y in (2, 6) and r["t"] == [y] + [1] * (sum(r["t"]) - y)
            )
            assert proper == v["products"][y]
            if y and r["H"] and p == 251:
                assert {
                    k: r[k]
                    for k in ("basic", "parents", "complement", "dual")
                    if k in r
                } == v["routes"]["1," + str(y)]
            if (
                contains("EBBBB", t)
                and y in range(2, 11, 2)
                and r["H"]
                and sum(r["t"]) - y <= 3
            ):
                print(t, y, r["H"], file=f)
    assert not expected
    print(p, len(rows), "diagram-length rows matched", flush=True)
    return sorted(rows, key=lambda r: (sum(r["t"]), r["t"], r["Y"]))


def replay(d, full):
    import results

    build(d)
    casimirs(d)
    rows = []
    for p in FIELDS:
        work = d / str(p)
        work.mkdir()
        call(work, [*PY, BASE / "tables.py", "G2", 36, p, 0, "table"])
        print("table", p, sha256((work / "table").read_bytes()).hexdigest(), flush=True)
        call(
            work,
            [d / "census", "table", "filtered", "rows", *(() if full else DECISIVE)],
            "log",
        )
        rows.append(check(work, p, full))
        call(work, [d / "maps", "table", ".", "nodes", "maps.txt"])
        call(work, [*PY, d / "relations.py", p])
        call(work, [d / "arrow", "table", d / "cas", "gECCAA-0-10"])
    if full:
        results.generate("G2", 30, *rows, False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "mode", choices=["audit", "decisive", "full"], nargs="?", default="decisive"
    )
    mode = parser.parse_args().mode
    with TemporaryDirectory(suffix=".nosync") as tmp:
        d = Path(tmp)
        prepare(d)
        if mode != "audit":
            replay(d, mode == "full")
        call(d, [*PY, "audit.py", "G2", 30])
        call(d, [*PY, HERE / "pages.py"])
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    print(
        mode,
        "passed, child CPU seconds",
        round(r.ru_utime + r.ru_stime, 3),
        "maxrss",
        r.ru_maxrss,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
