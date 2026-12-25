"""Cold replay. All output except the optional receipt is confined to a fresh workspace."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import time

BASE = Path(__file__).resolve().parent
ROOT = BASE.parent.parent
SHARED = BASE.parent / "frontier_20261220"
WINDOWS = BASE.parent / "su_windows_20261220"
GENERATOR = BASE.parent / "su3_generator_20261124"
SOURCE = (
    ROOT
    / "nonperturbative-lift/contributions/dot-r007-exact-input/phase34-public-q0-q1-replay.zip"
)
CASES = ("BBBBB7", "GDD10", "EBBBB7", "EBBBB9", "FCCB9")
PRIMES = (251, 239)
CPP = ["field", "prefix", "tail", "differential", "products", "rank"]
PY = [sys.executable, "-B", "-u"]


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def manifest():
    inputs = [
        *BASE.glob("*.py"),
        *BASE.glob("*.hpp"),
        *BASE.glob("*.cpp"),
        BASE / "census.json",
        BASE / "return.json",
        SOURCE,
        *(
            part
            for stem in ("basis", "frames", "maps")
            for part in sorted(
                (GENERATOR / "artifact_chunks").glob(stem + ".json.gz.part*")
            )
        ),
        *(
            f
            for f in (BASE / "comparison").iterdir()
            if f.suffix in (".py", ".cpp", ".json")
        ),
        *(
            (SOURCE.parent.parent / "dot-r007-t2-primary") / n
            for n in ("replay.py", "R007_recipe.json", "su30_0.json.gz")
        ),
        GENERATOR / "certificate/generator.json.gz",
        SHARED / "data/su3-32.json.gz",
        WINDOWS / "data/su3.csv.gz",
        SHARED / "tables.py",
        SHARED / "cartan.py",
        WINDOWS / "characters.py",
        WINDOWS / "colour.py",
        *(SHARED / (a + ".cpp") for a in [*CPP, "slots"]),
        *(SHARED / (a + ".hpp") for a in ("paths", "field", "tail", "rank")),
    ]
    return {str(p.relative_to(ROOT)): digest(p) for p in sorted(inputs)}


def parse(text, prime):
    it = iter(text.splitlines())
    result = {}
    assert "verified 15 normalizations" in text
    assert "raw norm " + str(2404682560 % prime) + "\n" in text
    for line in it:
        if not line.startswith("form "):
            continue
        _, name, *v = line.split()
        p, y, n, r, low, k, rank = map(int, v)
        assert p == prime and rank == k and name + str(y) not in result
        grid = [list(map(int, next(it).split())) for i in range(k)]
        assert all(len(row) == k for row in grid) and all(
            0 <= z < p for row in grid for z in row
        )
        result[name + str(y)] = dict(gram=grid, dimensions=[n, r, low, low + k])
    assert set(result) == set(CASES)
    return result


def residue(x, p):
    q = Fraction(x)
    return q.numerator * pow(q.denominator, -1, p) % p


def command(cwd, *args, save=None):
    print("run", cwd.name, *[Path(str(z)).name for z in args], flush=True)
    if save:
        with (cwd / save).open("w") as out:
            subprocess.run(args, cwd=cwd, stdout=out, check=True)
        return (cwd / save).read_text()
    subprocess.run(args, cwd=cwd, check=True)


def build(where, exact):
    cc = [os.environ.get("CXX", "c++"), "-O3", "-std=c++20"]
    libs = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
    gmp = []
    default = "/opt/homebrew" if sys.platform == "darwin" else "/usr"
    prefix = Path(os.getenv("GMP_PREFIX", default))
    if (prefix / "include").exists():
        gmp = ["-I" + str(prefix / "include"), "-L" + str(prefix / "lib")]
    command(
        where,
        *cc,
        "-I",
        SHARED,
        "-c",
        *(SHARED / (a + ".cpp") for a in [*CPP, "slots"]),
    )
    objects = [a + ".o" for a in CPP]
    for a in ["anchors", "form"]:
        extra = ["slots.o"] if a == "anchors" else []
        command(
            where,
            *cc,
            "-I",
            SHARED,
            BASE / (a + ".cpp"),
            *objects,
            *extra,
            *libs,
            "-o",
            a,
        )
    command(where, *cc, BASE / "lines.cpp", "-o", "lines")
    command(exact, *PY, BASE / "rbuild.py")
    command(exact, *cc, *gmp, "qpanel.cpp", *libs, "-lgmpxx", "-lgmp", "-o", "qpanel")


def replay(where):
    start = time.monotonic()
    inputs = manifest()
    where.mkdir(parents=True, exist_ok=False)
    exact = where / "rational"
    exact.mkdir()
    os.environ.update(
        OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="2"
    )
    for src in ["census.py", "review.py", "singletons.py", "return_test.py"]:
        command(where, *PY, BASE / src)
    build(where, exact)
    command(where, *PY, SHARED / "cartan.py", "tables", "FCCB", "EBBBB")
    command(where, where / "anchors", "tables", save="anchors.txt")
    command(where, *PY, BASE / "parent.py", "--solve")
    command(where, *PY, BASE / "seed.py")
    modular = {}
    hashes = {}
    for p in (*PRIMES, 0):
        wd = where / str(p) if p else exact
        if p:
            wd.mkdir()
        shutil.copyfile(where / "anchors.txt", wd / "anchors.txt")
        command(wd, *PY, BASE / "seed.py", str(p))
        if p:
            command(wd, *PY, BASE / "colour_norm.py", str(p))
        else:
            command(wd, *PY, BASE / "rcolour.py")
        hashes[str(p)] = {
            n: digest(wd / n)
            for n in ["adjoint", "strings", "metric", "source", "native", "seed"]
        }
        if p:
            log = command(wd, where / "form", save="forms.txt")
            modular[str(p)] = parse(log, p)
            print("independent dense reduction", p, "passed", flush=True)
    assert len({row["native"] for row in hashes.values()}) == 1
    command(exact, where / "lines")
    out = {}
    for name in CASES:
        command(exact, exact / "qpanel", name)
        command(exact, *PY, BASE / "radial.py", name)
        row = out[name] = json.loads((exact / (name + ".summary")).read_text())
        for p in PRIMES:
            ref = modular[str(p)][name]
            assert ref["dimensions"] == row["dimensions"]
            assert ref["gram"] == [[residue(x, p) for x in r] for r in row["gram"]]
        print(name, "both full matrices agree", flush=True)
    command(where, *PY, BASE / "comparison/check.py", where)
    assert inputs == manifest()
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    print(
        "wall",
        round(time.monotonic() - start, 6),
        "child cpu",
        usage.ru_utime + usage.ru_stime,
        "max child rss bytes",
        usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024),
    )
    return dict(
        inputs=inputs,
        files=hashes,
        modular=modular,
        exact=out,
        anchors=(where / "anchors.txt").read_text().splitlines(),
        seed_sha256=digest(where / "seed-rational"),
        cartan_sha256=digest(where / "tables"),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--scratch", type=Path, required=True, help="fresh directory to create"
    )
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    data = (
        json.dumps(replay(args.scratch.resolve()), sort_keys=True, indent=1) + "\n"
    ).encode()
    path = BASE / "radial.json"
    if args.record:
        path.write_bytes(data)
    assert path.read_bytes() == data
    print("verified", sha256(data).hexdigest())
