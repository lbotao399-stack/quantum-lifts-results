"""Build and replay a full Taylor window including all independent controls."""

import argparse
import hashlib
import gzip
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
from tempfile import TemporaryDirectory

from results import generate, ROOT

UNITS = "field slots prefix tail differential products rank generated census".split()
CXX = os.environ.get("CXX", "c++")
LIBS = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
ENV = dict(
    os.environ,
    PYTHONHASHSEED="0",
    PYTHONDONTWRITEBYTECODE="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="3",
)
for key in ["TIMINGS", "CHECK", "VERBOSE", "PYTHONOPTIMIZE", "G2_WORK", "PYTHONPATH"]:
    ENV.pop(key, None)


def usage():
    q = resource.getrusage(resource.RUSAGE_CHILDREN)
    return q.ru_utime + q.ru_stime, q.ru_maxrss


def call(cmd, cwd):
    start, _ = usage()
    subprocess.run(list(map(str, cmd)), cwd=cwd, env=ENV, check=True)
    end, rss = usage()
    print(
        "child",
        Path(cmd[0]).name,
        str(cmd[-1]).replace(str(cwd), "$TMP"),
        round(end - start, 3),
        "CPU seconds, cumulative child peak",
        rss,
        flush=True,
    )


def versions(group):
    print(platform.system(), platform.machine(), platform.python_version(), flush=True)
    print(
        subprocess.check_output([CXX, "--version"], text=True).splitlines()[0],
        flush=True,
    )
    files = [ROOT / (s + ".cpp") for s in UNITS + ["arithmetic"]]
    files += [
        ROOT / s
        for s in [
            "field.hpp",
            "paths.hpp",
            "tail.hpp",
            "rank.hpp",
            "census.hpp",
            "tables.py",
            "run.py",
            "audit.py",
            "results.py",
            "manifest.py",
            "native_counts.py",
        ]
    ]
    shared = ROOT.parent / "su_windows_20261220"
    files += [shared / s for s in ["characters.py", "review.py"]]
    if group == "G2":
        files += [
            ROOT / s for s in ["g2_control.py", "reference.py", "data/g2-23.json.gz"]
        ]
        files += [
            ROOT.parent / "g2_d2_20261219" / s
            for s in ["characters.py", "colour.py", "young.py"]
        ]
    else:
        files += [
            shared / s for s in ["colour.py", "data/su3.json.gz", "data/su3.csv.gz"]
        ]
        files += [
            ROOT / s
            for s in [
                "verify_su.py",
                "unitary.py",
                "incidence.cpp",
                "cartan.cpp",
                "maps.cpp",
                "extra.py",
                "verify_product.cpp",
                "relations.py",
                "cartan.py",
            ]
        ]
    for f in files:
        print(
            hashlib.sha256(f.read_bytes()).hexdigest(),
            f.relative_to(ROOT.parent),
            flush=True,
        )


def compile_all(tmp):
    for name in UNITS + ["arithmetic"]:
        call(
            [
                CXX,
                "-std=c++17",
                "-O3",
                "-Wall",
                "-c",
                ROOT / (name + ".cpp"),
                "-o",
                name + ".o",
            ],
            tmp,
        )
    call([CXX, *(s + ".o" for s in UNITS), *LIBS, "-o", "census"], tmp)
    call([CXX, "field.o", "arithmetic.o", *LIBS, "-o", "arithmetic"], tmp)
    call([tmp / "arithmetic"], tmp)


def replay(tmp, group, cap, prime, subset=()):
    d = tmp / str(prime)
    d.mkdir()
    py = [sys.executable, "-B", "-u"]
    fold = int(prime == 251 and group == "SU3")
    call([*py, ROOT / "tables.py", group, cap, prime, fold, "tables"], d)
    call(
        [
            tmp / "census",
            "tables",
            "filtered" if prime == 251 else "dense",
            "rows",
            *subset,
        ],
        d,
    )
    path = d / "rows"
    print(
        "rows", group, prime, hashlib.sha256(path.read_bytes()).hexdigest(), flush=True
    )
    return path


def review_su(tmp, record):
    py = [sys.executable, "-B", "-u"]
    from extra import prepare, lower

    for name in ("incidence", "verify_product", "cartan", "maps"):
        d = tmp / ("incidence" if name in ("incidence", "verify_product") else "cartan")
        if name in ("incidence", "cartan"):
            d.mkdir()
        call(
            [
                CXX,
                "-std=c++17",
                "-O3",
                "-Wall",
                ROOT / (name + ".cpp"),
                *(tmp / (u + ".o") for u in UNITS if u != "census"),
                *LIBS,
                "-o",
                name,
            ],
            d,
        )
        if name == "incidence":
            call([*py, ROOT / "tables.py", "SU3", 32, 239, 1, "tables"], d)
            call([d / name, "tables"], d)
        elif name == "verify_product":
            call(
                [
                    tmp / "census",
                    "tables",
                    "filtered",
                    "rows",
                    "CCCBB",
                    "DCBBB",
                    "DCCBA",
                ],
                d,
            )
            prepare(d, d / "rows")
            call([d / name, "tables", "parents"], d)
        elif name == "maps":
            lower(d)
            call([d / name, "tables", "lower", "maps.txt"], d)
            call([*py, ROOT / "relations.py"], d)
        else:
            call(
                [
                    *py,
                    ROOT / "cartan.py",
                    "tables",
                    "HDD",
                    "GED",
                    "FBBBB",
                    "EDDB",
                    "DCCBB",
                    "CCCBB",
                    "CCBBBA",
                    "CBBBBAA",
                ],
                d,
            )
            call([d / name, "tables"], d)
            raw = (d / "routes").read_bytes()
            output = ROOT / "data" / "su3-32-cartan.jsonl.gz"
            if record:
                output.write_bytes(gzip.compress(raw, mtime=0))
            assert gzip.decompress(output.read_bytes()) == raw
            print(output.name, hashlib.sha256(raw).hexdigest(), flush=True)


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("group", choices=["G2", "SU3"])
    p.add_argument("--scratch", type=Path)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    group = args.group
    cap = {"G2": 25, "SU3": 32}[group]
    versions(group)
    with TemporaryDirectory(dir=args.scratch, suffix=".nosync") as folder:
        d = Path(folder).resolve()
        py = [sys.executable, "-B", "-u"]
        call(
            [
                *py,
                "-c",
                "import numpy,flint;print(numpy.__version__,flint.__version__,flint.__FLINT_VERSION__)",
            ],
            d,
        )
        compile_all(d)
        a = replay(d, group, cap, 251)
        subset = ()
        if group == "SU3":
            from verify_su import controls

            subset = controls()
        b = replay(d, group, cap, 239, subset)
        if group == "SU3":
            review_su(d, args.record)
        generate(group, cap, a, b, args.record)
        call([*py, "-S", ROOT / "audit.py", group, cap], d)
        if group == "G2":
            call([*py, ROOT / "g2_control.py", d], d)
        print(
            "scratch bytes", sum(f.stat().st_size for f in d.rglob("*") if f.is_file())
        )
    print(group, "COMPLETE FRONTIER REPLAY PASSED", cap)


if __name__ == "__main__":
    main()
