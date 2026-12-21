"""Rebuild in scratch with the published endpoint code and the nine-colour changes."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import flint

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "so11_window_20261220"
FRONT = ROOT.parent / "frontier_20261220"
CHAR = ROOT.parent / "su_windows_20261220"
CXX = os.environ.get("CXX", "c++")
BLAS = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
ENV = dict(
    os.environ,
    CHARACTERS=str(CHAR),
    PYTHONDONTWRITEBYTECODE="1",
    PYTHONHASHSEED="0",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    VECLIB_MAXIMUM_THREADS="2",
)
for k in "VERIFY DETAIL NOSECTION SHORT CHECK FULL TRACE EXCESS EVEN BASISMB OMIT PYTHONOPTIMIZE".split():
    ENV.pop(k, None)
CPP = "base single scalar delete ident fast quotient".split()
SOURCES = (
    [OLD / (p + ".cpp") for p in CPP]
    + sorted(OLD.glob("*.hpp"))
    + [
        OLD / (s + ".py")
        for s in "local loop insert endone gauge rational spectrum spin edges".split()
    ]
)


def pins():
    print(
        platform.system(),
        platform.machine(),
        platform.python_version(),
        flint.__version__,
    )
    print(subprocess.check_output([CXX, "--version"], text=True).splitlines()[0])
    files = SOURCES + [
        OLD / f for f in ("scope.py", "scope.csv.gz", "review_native.py")
    ]
    files += [p for p in ROOT.iterdir() if p.suffix in (".py", ".patch", ".cpp")]
    files += [
        FRONT / f
        for f in ("field.cpp", "field.hpp", "slots.cpp", "paths.hpp", "arithmetic.cpp")
    ]
    files += [CHAR / f for f in ("aggregate.py", "review.py", "characters.py")]
    for p in sorted(files):
        print(hashlib.sha256(p.read_bytes()).hexdigest(), p.relative_to(ROOT.parent))


def usage():
    x = resource.getrusage(resource.RUSAGE_CHILDREN)
    return x.ru_utime + x.ru_stime, x.ru_maxrss


def call(cmd, log=None, append=False, **opts):
    a = usage()[0]
    if log:
        with open(log, "a" if append else "w") as f:
            subprocess.run(cmd, env=dict(ENV, **opts), check=True, stdout=f)
    else:
        subprocess.run(cmd, env=dict(ENV, **opts), check=True)
    b, r = usage()
    print(log or cmd[-1], round(b - a, 3), "CPU seconds", r, "maximum RSS", flush=True)


def py(name, *args, **opts):
    call([sys.executable, "-Bu", name, *args], **opts)


def prepare():
    ENV["PYTHONPATH"] = str(Path.cwd())
    for f in SOURCES + [ROOT / "mixed.cpp"]:
        shutil.copyfile(f, f.name)
    call(["patch", "-p0", "-i", ROOT / "so9.patch"])
    opts = [CXX, "-std=c++20", "-O3", "-I", FRONT]
    call([*opts, "-c", FRONT / "field.cpp", "-o", "field.o"])
    gmp = []
    home = Path(os.environ.get("GMP_PREFIX", "/opt/homebrew"))
    if home.exists():
        gmp = ["-I" + str(home / "include"), "-L" + str(home / "lib")]
    for p in CPP + ["mixed", "arithmetic"]:
        src = FRONT / "arithmetic.cpp" if p == "arithmetic" else p + ".cpp"
        libs = [*gmp, "-lgmpxx", "-lgmp"] if p == "quotient" else ["-lz"]
        call([*opts, src, "field.o", *libs, *BLAS, "-o", p])
    call(["./arithmetic"])
    for f in ["edges.py", "spectrum.py", "spin.py"]:
        py(f)
    for p in ["251", "239"]:
        for src, fn in [("local", "rules"), ("loop", "loop"), ("insert", "in")]:
            py(src + ".py", p, log=fn + p)
        call(["./ident", "rules" + p], log="ident" + p + ".log")


def label(t):
    return "".join(chr(i + 64) for i in t)


def modular(p):
    from pages import admitted

    terms = {}
    for row in json.load(open("e1.json")):
        t = tuple(row["t"])
        n = max((m for _, q, m in row["dims"] if q == 0), default=0)
        if n and admitted(t):
            terms[label(t)] = (sum(t), n)

    def select(*degrees):
        return [
            s
            for s in sorted(terms, key=lambda s: (terms[s], s))
            if terms[s][0] in degrees
        ]

    def run(name, tag, seq, append=False, **kw):
        call(
            ["./" + name, "rules" + p, "b" + p, *seq],
            log=tag + p + ".log",
            append=append,
            **kw,
        )

    run("base", "base", select(*range(10, 16)), VERIFY="1")
    run("base", "base", select(16), append=True, NOSECTION="1", BASISMB="1350")
    run("single", "single", select(*range(12, 17)))
    run("scalar", "scalar", select(10, 12, 14, 16))
    run("delete", "delete", select(*range(12, 17)))
    run("fast", "even", select(*range(11, 17)), EVEN="1", SHORT="1")
    run("fast", "odd", select(15), EXCESS="2", SHORT="1")
    run("fast", "odd", select(16), append=True, EXCESS="3", SHORT="1")
    run(
        "fast",
        "omit",
        "FEBBA FDCBA FDBBB FDBBAA FCCBB EECBA EEBBB EEBBAA EDCBB EDCBAA".split(),
        EXCESS="2",
        OMIT="EDBBB",
        SHORT="1",
    )
    run("mixed", "mixed", ["13", *select(15, 16)])
    run("mixed", "mixed", ["14", "DDDBAA", "EEDB", "EDDBA"], append=True, CHECK="1")
    run("mixed", "audit", ["13", "EEE", "FED", "EEDA"], CHECK="1")
    run("fast", "raw", ["EDBBB", "EED", "FED"], CHECK="1")


def exact():
    from pages import rows, name, admitted
    from spin import allr

    h = {t: list(map(int, v[2 : v.index("cpu") : 3])) for t, v in rows("base251", "e2")}
    x = allr(h)
    tops = sorted(name(t) for t, v in h.items() if sum(t) % 2 and v[0])
    py("rational.py", "10", *tops, log="rational.log")
    one = sorted(
        name(t)
        for t, v in x.items()
        if admitted(t) and not sum(t) % 2 and v[1, 0] + v[0, 1]
    )
    one.append("EDBBB")
    for i, s in enumerate(one):
        print("reconstruction", s, flush=True)
        py("endone.py", s, s + ".sparse", log="one.log", append=bool(i))
        py("gauge.py", s, log="one.log", append=True)
        call(["./quotient", "251", s], log="one.log", append=True)
        for ext in ["sparse", "gauge"]:
            Path(s + "." + ext).unlink()
    py(ROOT / "restriction.py", "EDBBB")


def main(work, record):
    os.chdir(work)
    sys.path.insert(0, str(work))
    pins()
    prepare()
    for prime in ("251", "239"):
        modular(prime)
    exact()
    py(ROOT / "native.py", *(["--record"] if record else []))
    print("verified", usage())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--scratch", type=Path, help="retain work in this new directory"
    )
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if args.scratch:
        args.scratch.mkdir()
        main(args.scratch.resolve(), args.record)
    else:
        with TemporaryDirectory() as tmp:
            main(Path(tmp).resolve(), args.record)
