"""Rebuild generation bounds for the protected image at both primes."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import sys, subprocess, platform
import flint, numpy
from primary import ROOT, BASE as DATA, cartan, candidates, scope

ALG = ROOT.parent
WIN = ALG / "su3_window_20261221"
sys.path.insert(0, str(WIN))
from replay import BASE, CXX, LIB, PY, call

if not __debug__:
    raise RuntimeError("enable assertions")


def pins():
    print(
        platform.system(),
        platform.machine(),
        platform.python_version(),
        flint.__version__,
        numpy.__version__,
        flush=True,
    )
    print(subprocess.check_output([CXX, "--version"], text=True).splitlines()[0])
    files = set(ROOT.glob("*.py"))
    files.update(
        [
            WIN / "replay.py",
            WIN / "window.py",
            WIN / "level35/relations.py",
            WIN / "level35/parents.py",
        ]
    )
    files.update(
        BASE / x
        for x in [
            "maps.cpp",
            "cartan.py",
            "cartan.cpp",
            "field.hpp",
            "tail.hpp",
            "rank.hpp",
            "census.hpp",
            "paths.hpp",
        ]
    )
    files.update(BASE / (s + ".cpp") for s in OBJECTS)
    files.update(
        ALG / "su_windows_20261220" / s
        for s in [
            "review.py",
            "characters.py",
            "data/su3.csv.gz",
            "data/su4.csv.gz",
            "data/su3.json.gz",
            "data/su4.json.gz",
        ]
    )
    files.update(
        DATA / s
        for s in [
            "su3-36.json.gz",
            "su3-36-cartan.jsonl.gz",
            "su3-36.csv.gz",
            "fates.csv.gz",
        ]
    )
    for f in sorted(files):
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(ALG))
    sys.stdout.flush()


OBJECTS = (
    "field",
    "slots",
    "prefix",
    "tail",
    "rank",
    "differential",
    "products",
    "generated",
)


def build(work):
    flags = [CXX, "-std=c++17", "-O3", "-Wall", "-I", BASE]
    objects = []
    for s in OBJECTS:
        objects.append(s + ".o")
        call(work, [*flags, "-c", BASE / (s + ".cpp"), "-o", objects[-1]])
    for name in ("maps", "cartan"):
        src = (BASE / (name + ".cpp")).read_text()
        assert src.count("P == 251") == 1
        src = src.replace("P == 251", "(P == 251 || P == 239)")
        if name == "maps":
            old = "y > 9 || degree(t) - y > 5"
            assert src.count(old) == 1
            src = src.replace(old, "y > 13 || degree(t) - y > 8")
        (work / (name + ".cpp")).write_text(src)
        call(work, [*flags, name + ".cpp", *objects, *LIB, "-o", name])


def generated(work, p):
    d = work / str(p)
    d.mkdir()
    nodes = scope()
    with (d / "subset").open("w") as f:
        for t, y in sorted(nodes):
            print(t, y, cartan.get((t, y), 0), file=f)
    # The Weyl frames have entries with denominators dividing four.
    # Change the field in the integer character and exchange builder.
    src = (BASE / "cartan.py").read_text()
    assert src.count("251") == 4
    mod = src.replace("251", str(p))
    import contextlib

    namespace = dict(__file__=str(BASE / "cartan.py"), __name__="weyl")
    exec(compile(mod, str(BASE / "cartan.py"), "exec"), namespace)
    with (d / "table").open("w") as f, contextlib.redirect_stdout(f):
        namespace["make"](
            [tuple(ord(x) - 64 for x in s) for s in sorted(set(a for a, _ in nodes))]
        )
    print("prime", p, len(candidates()), flush=True)
    call(d, [work / "cartan", "table"], "log")
    call(d, [work / "maps", "table", "subset", "operations"])
    for name in ("table", "routes", "operations"):
        print(name, sha256((d / name).read_bytes()).hexdigest(), flush=True)
    call(d, [*PY, ROOT / "relations.py", p])


def run(work):
    pins()
    for name in ("counts", "tests", "primary"):
        call(work, [*PY, ROOT / (name + ".py")])
    build(work)
    for p in (251, 239):
        generated(work, p)
    print("verified full relation check", flush=True)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        run(Path(tmp))
