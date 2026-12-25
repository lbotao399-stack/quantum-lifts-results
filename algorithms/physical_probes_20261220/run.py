"""Recompute the predeclared block and calibration in a fresh directory."""

from pathlib import Path
from hashlib import sha256
import gzip
import json
import os
import subprocess
import sys
import resource
import time

base = Path(__file__).resolve().parent
physical = base.parent / "su3_primary_20261220"
form = base / "data"


def invoke(dest, args, stdin=None):
    print("execute", *[Path(str(v)).name for v in args], flush=True)
    subprocess.run(args, input=stdin, cwd=dest, check=True)


def read(x):
    raw = x.read_bytes()
    return gzip.decompress(raw) if x.suffix == ".gz" else raw


def check_data(dest):
    for f in sorted(form.iterdir()):
        if f.name.startswith("."):
            continue
        r = read(dest / f.name)
        actual = sha256(r).hexdigest()
        print("member", f.name, len(r), actual, flush=True)
        if f.name in ("forms.json.gz", "branch.json"):
            assert read(f) == r
        elif f.name in ("structured.jsonl.gz", "random.jsonl.gz"):
            for a, b in zip(r.splitlines(), read(f).splitlines(), strict=True):
                x, y = json.loads(a), json.loads(b)
                assert x["matrix"] == y["matrix"]
                assert x.get("exact_40") == y.get("exact_40")
                for c, d in zip(x["centre"], y["centre"], strict=True):
                    assert abs(c - d) <= x["radius"] + y["radius"]
        elif f.name == "spectrum.json":
            a, b = json.loads(r), json.loads(read(f))
            assert a["decision"] == b["decision"]
            assert a["comparisons"] == b["comparisons"]
            for k in ("energy", "internal"):
                x, y = a[k], b[k]
                for c, d in zip(x["centres"], y["centres"], strict=True):
                    assert abs(c - d) <= x["radius"] + y["radius"]
        elif f.name == "references.json":
            assert json.loads(r)["calibration"] == json.loads(read(f))["calibration"]
        else:
            assert f.name in ("energy.vectors.gz", "internal.vectors.gz")


def run(where):
    start = time.monotonic()
    os.environ.update(
        OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1"
    )
    sha = lambda f: sha256(f.read_bytes()).hexdigest()
    locked = json.loads((physical / "radial.json").read_bytes())
    for f, v in locked["inputs"].items():
        assert sha(base.parents[1] / f) == v
    for f, v in json.loads((base / "inputs.json").read_bytes()).items():
        assert sha(base.parents[1] / f) == v
    py = [sys.executable, "-B", "-u"]
    # reference.py creates the new directory. It checks the original registration
    # before using a seed. A replay is not an independent validation sample.
    invoke(base, [*py, base / "reference.py", where])

    def call(name, *args):
        invoke(where, [*py, base / name, *args])

    for f in ["rbuild.py", "rcolour.py"]:
        invoke(where, [*py, physical / f])
    for f in ["adjoint", "metric"]:
        assert sha(where / f) == locked["files"]["0"][f]
    call("branch.py")
    call("check_words.py")
    prefix = Path(
        os.environ.get(
            "GMP_PREFIX", "/opt/homebrew" if sys.platform == "darwin" else "/usr"
        )
    )
    blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
    cc = [
        os.environ.get("CXX", "c++"),
        "-O3",
        "-std=c++20",
        "-I.",
        "-I" + str(prefix / "include"),
        "-L" + str(prefix / "lib"),
    ]
    for f in ["states", "marks"]:
        invoke(where, [*cc, base / (f + ".cpp"), *blas, "-lgmpxx", "-lgmp", "-o", f])
    tasks = (where / "jobs").read_bytes()
    invoke(where, [where / "states"], tasks)
    args = [t.split()[0] for t in tasks.decode().splitlines()]
    call("solve.py", *args)
    for v, opts in [([], []), (["reverse"], ["--other"])]:
        for s in ["0", "4", "2"]:
            invoke(where, [where / "marks", s, *v], tasks)
        call("forms.py", *opts)
    call("spectrum.py", ".", ".", ".")
    call("review_forms.py", ".")
    call("review_statistics.py", ".")
    check_data(where)
    # Independently enclose the published files, even across BLAS versions.
    call("review_statistics.py", form)
    call("review_forms.py", form, where)
    for t in args:
        print("system", t, sha(where / (t + ".system")), sha(where / (t + ".kernel")))
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    print(
        "verified",
        round(time.monotonic() - start, 6),
        usage.ru_utime + usage.ru_stime,
        usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    assert len(sys.argv) == 2
    run(Path(sys.argv[1]).resolve())
