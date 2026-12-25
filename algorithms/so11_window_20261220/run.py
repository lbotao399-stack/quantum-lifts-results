"""Full independent checks. Write intermediate logs and matrices only in the scratch directory."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
from tempfile import TemporaryDirectory

import flint

ROOT = Path(__file__).resolve().parent
SHARED = ROOT.parent / "frontier_20261220"
CXX = os.environ.get("CXX", "c++")
BLAS = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
ENV = dict(
    os.environ,
    PYTHONDONTWRITEBYTECODE="1",
    PYTHONHASHSEED="0",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="2",
)
for k in (
    "VERIFY DETAIL NOSECTION SHORT CHECK FULL TRACE EXCESS EVEN PYTHONOPTIMIZE".split()
):
    ENV.pop(k, None)


def usage():
    x = resource.getrusage(resource.RUSAGE_CHILDREN)
    return x.ru_utime + x.ru_stime, x.ru_maxrss


def call(name, cmd, log=None, append=False, **kw):
    a, _ = usage()
    if log:
        with open(log, "a" if append else "w") as out:
            subprocess.run(
                list(map(str, cmd)), env=dict(ENV, **kw), stdout=out, check=True
            )
    else:
        subprocess.run(list(map(str, cmd)), env=dict(ENV, **kw), check=True)
    b, rss = usage()
    print(name, "CPU", round(b - a, 3), "child peak", rss, flush=True)


def py(name, *args, **kw):
    call(name, [sys.executable, "-B", "-u", ROOT / (name + ".py"), *args], **kw)


def versions():
    print(
        platform.system(),
        platform.machine(),
        platform.python_version(),
        flint.__version__,
    )
    print(subprocess.check_output([CXX, "--version"], text=True).splitlines()[0])
    files = sorted(
        f
        for f in ROOT.iterdir()
        if f.suffix in (".py", ".cpp", ".hpp") or f.name == "scope.csv.gz"
    )
    files += [
        SHARED / s
        for s in ["field.cpp", "field.hpp", "paths.hpp", "slots.cpp", "arithmetic.cpp"]
    ]
    files += [
        SHARED.parent / "su_windows_20261220" / s
        for s in ["characters.py", "aggregate.py", "review.py"]
    ]
    for f in files:
        print(hashlib.sha256(f.read_bytes()).hexdigest(), f.relative_to(ROOT.parent))


def build():
    opts = [CXX, "-std=c++20", "-O3", "-I", SHARED]
    call("field", [*opts, "-c", SHARED / "field.cpp", "-o", "field.o"])
    gmp = []
    home = os.getenv("GMP_PREFIX", "/opt/homebrew")
    if Path(home).exists():
        gmp = ["-I" + home + "/include", "-L" + home + "/lib"]
    for prog in [
        "arithmetic",
        "base",
        "single",
        "scalar",
        "delete",
        "ident",
        "fast",
        "quotient",
    ]:
        d = SHARED if prog == "arithmetic" else ROOT
        extra = [*gmp, "-lgmpxx", "-lgmp"] if prog == "quotient" else ["-lz"]
        call(
            "compile " + prog,
            [*opts, d / (prog + ".cpp"), "field.o", *extra, *BLAS, "-o", prog],
        )
    call("field checks", ["./arithmetic"])


def label(t):
    return "".join(chr(i + 64) for i in t)


def modular(p):
    p = str(p)
    for prog, path in [("local", "rules"), ("loop", "loop"), ("insert", "in")]:
        py(prog, p, log=path + p)
    names = {}
    for row in json.load(open("e1.json")):
        peak = max([0] + [z for a, b, z in row["dims"] if not b])
        if peak:
            names[label(row["t"])] = (sum(row["t"]), -peak)
    assert len(names) == 448

    def choose(degrees):
        return [
            s
            for s in sorted(names, key=lambda k: (names[k], k))
            if names[s][0] in degrees
        ]

    def run(prog, shapes, log, **kw):
        call(
            log + p,
            ["./" + prog, "rules" + p, "b" + p, *shapes],
            log + p + ".log",
            **kw,
        )

    run("base", choose(range(12, 19)), "base", VERIFY="1")
    call("hooks" + p, ["./ident", "rules" + p], "ident" + p + ".log")
    run("single", choose(range(14, 19)), "singleall")
    run("scalar", choose(range(12, 19, 2)), "scalarall")
    run("delete", choose(range(14, 19)), "deleteall")
    run("fast", choose(range(13, 19)), "evenall", EVEN="1", SHORT="1")
    run("fast", choose([17]), "oddall", EXCESS="2", SHORT="1")
    run("fast", ["GEC", "ECCBB", "HEC", "FFE", "HDCB"], "fastcheck", CHECK="1")


def exact():
    sys.path.insert(0, str(ROOT))
    from spin import allr

    h = {}
    for line in open("base251.log"):
        if line.startswith("e2 "):
            _, s, *v = line.partition(" cpu")[0].split()
            h[tuple(ord(i) - 64 for i in s)] = list(map(int, v[2::3]))
    assert len(h) == 448
    x = allr(h)
    a = [label(t) for t, v in h.items() if sum(t) % 2 and v[0]]
    b = sorted(
        label(t) for t, v in x.items() if sum(t) in (16, 18) and v[1, 0] + v[0, 1]
    )
    assert (len(a), len(b)) == (29, 43)
    py("rational", 12, *a, log="rational.log")
    log = "one.log"
    for i, s in enumerate(b):
        print("one leg", s, flush=True)
        py("endone", s, s + ".sparse", log=log, append=bool(i))
        py("gauge", s, log=log, append=True)
        call(s, ["./quotient", "251", s], log, True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--scratch", type=Path, help="retain temporary files in a new directory"
    )
    parser.add_argument(
        "--record", action="store_true", help="write the manifest after verification"
    )
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        if args.scratch:
            args.scratch.mkdir()
        os.chdir(args.scratch or temp)
        versions()
        py("scope")
        py("spectrum")
        py("spin")
        build()
        modular(251)
        modular(239)
        exact()
        py("manifest", *(["--record"] if args.record else []))
        py("review_native")
        print("verified", usage())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
