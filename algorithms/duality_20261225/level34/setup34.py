"""Build the nine-colour resolution inside an empty scratch directory."""

from pathlib import Path
from shutil import copyfile
import os
import subprocess
import sys

from data34 import B, HERE, ODD, name

sys.path.insert(0, str(ODD))
from run import nine, EARLY, LATE

FLAGS = [nine.CXX, "-std=c++20", "-O3", "-I", nine.FRONT]
ENV = {**nine.ENV, "VECLIB_MAXIMUM_THREADS": "1", "BASISMB": "240", "VERIFY": "1"}


def run(*args, **opts):
    return subprocess.check_output(args, env={**ENV, **opts}, text=True)


def change(path, old, new):
    path = Path(path)
    s = path.read_text()
    assert s.count(old) == 1, (path, old)
    path.write_text(s.replace(old, new))


def compile_one(n):
    run(*FLAGS, n + ".cpp", "field.o", "-lz", *nine.BLAS, "-o", n)


def stage():
    """Run in temporary storage. No dependency on a second checkout."""
    assert not list(Path.cwd().iterdir())
    ENV["PYTHONPATH"] = str(Path.cwd())
    os.environ["CHARACTERS"] = str(nine.CHAR)
    for f in nine.SOURCES:
        copyfile(f, f.name)
    for f in [nine.ROOT / "so9.patch", ODD / "cache.patch", ODD / "group.patch"]:
        run("patch", "-s", "-p0", "-i", f)
    for n in (
        "rank.cpp",
        "group.hpp",
        "backward.hpp",
        "exchange.hpp",
        "products.cpp",
        "short.cpp",
    ):
        copyfile(ODD / n, n)
    run("patch", "-s", "-p0", "-i", HERE / "temporary.patch")
    run("patch", "-s", "-p0", "-i", HERE / "paired.patch")
    for f in ("evaluation.hpp", "sparse.hpp", "spectator.cpp", "second.cpp"):
        copyfile(HERE / f, f)
    Path("paths2.hpp").write_text(
        (nine.ROOT / "mixed.cpp").read_text().split("struct Lifted {")[0]
    )
    Path("lower.hpp").write_text(
        (EARLY / "probes.cpp").read_text().split("void test(")[0]
    )
    change("core.hpp", "Letter G[64]", "Letter G[66]")
    change("core.hpp", "rules[4][64]", "rules[4][66]")
    change("scalar.hpp", "assert(k <= 8)", "assert(k <= 10)")
    change(
        "scalar.hpp",
        "      if (r == k) {",
        "      if (j+r>6 && j+r!=degree(t)) continue;\n      if (r == k) {",
    )
    low = [
        name(t)
        for t, v in B.items()
        if sum(t) == 11
        and len(t) <= 3
        and v["checks"].get("open")
        and v["checks"]["open"][1][2]
    ]
    assert len(low) == 11
    change(
        "short.cpp",
        '"FE", "FDA", "FCB", "EDB", "DDC"',
        ", ".join('"' + t + '"' for t in low),
    )
    copyfile("rank.cpp", "top.cpp")
    change("top.cpp", "i <= degree(t.s) - 10", "i == 0")
    # Preserve the length-fourteen probe and vary the output shape only.
    src = (LATE / "probes.cpp").read_text().split('  test(part("GCCB"));')[0]
    Path("one.cpp").write_text(
        src + "  for (int i=3;i<argc;i++)test(part(argv[i]));\n}\n"
    )
    change("one.cpp", "assert(argc == 3);", "assert(argc >= 3);")
    copyfile(nine.FRONT / "field.cpp", "arithmetic.cpp")
    change("arithmetic.cpp", '#include "field.hpp"', '#include "sparse.hpp"')
    change(
        "arithmetic.cpp",
        "  // Centered input",
        "  if (Int(m)*n*k>=30000 && sparse_add(c,a,b,factor)) return;\n  // Centered input",
    )
    run(*FLAGS, "-c", "arithmetic.cpp", "-o", "field.o")
    for exe in (
        "rank",
        "base",
        "fast",
        "short",
        "top",
        "spectator",
        "second",
        "one",
        "products",
    ):
        compile_one(exe)
    for p in ("251", "239"):
        for script, tag in (("local", "rules"), ("loop", "loop"), ("insert", "in")):
            Path(tag + p).write_text(run(sys.executable, "-Bu", script + ".py", p))
