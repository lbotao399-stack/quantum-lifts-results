"""Test the three restricted maps on the free and four-plane images."""

from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import os

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "level34"))
import relations34 as rel  # noqa: E402
from data34 import ALG, C, PLANE, name  # noqa: E402
from branch import A, terms, rec  # noqa: E402


def script(p):
    for j, s in enumerate(A):
        tlist = sorted(terms(s).items())
        print(len(tlist))
        for t, m in tlist:
            y = sum(t) - 2
            rows = PLANE[t, y]
            assert rows == C[t]["stable_image"][y]
            free = C[t]["stable"][y]
            print(name(t), y, m, free, rows)
            z = rec(A[j - 1], s, t) if j else {}
            print(len(z))
            for (u, k, i), c in sorted(z.items()):
                print(name(u), k, i, c.numerator * pow(c.denominator, -1, p) % p)


def run(w):
    # Use the same planes and all predecessors of the listed outputs.
    rel.OPEN = list(terms(A[-1]))
    rel.programs(w)
    front = rel.stage.FRONT
    call = rel.previous.call
    call(
        w,
        rel.stage.CXX,
        "-std=c++20",
        "-O3",
        "-I",
        front,
        HERE / "sequence.cpp",
        front / "field.cpp",
        *rel.stage.LIB,
        "-o",
        "sequence",
    )
    for p in (251, 239):
        d = w / str(p)
        d.mkdir()
        for z in ("r7", "r4", "source", "pick"):
            (d / z).mkdir()
        for r in ("7", "4"):
            with (d / ("w" + r)).open("w") as f:
                call(
                    d, sys.executable, "-B", w / "assembly.py", ALG, r, str(p), stdout=f
                )
            with (d / ("l" + r)).open("w") as f:
                call(d / ("r" + r), w / "planes", "../w" + r, stdout=f)
            print(p, r, sha256((d / ("w" + r)).read_bytes()).hexdigest(), flush=True)
        with (d / "input").open("w") as f, redirect_stdout(f):
            script(p)
        print(
            p,
            "coefficients",
            sha256((d / "input").read_bytes()).hexdigest(),
            flush=True,
        )
        call(d, w / "sequence", str(p))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for k in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[k] = "1"
    with TemporaryDirectory(suffix=".nosync") as tmp:
        run(Path(tmp).resolve())
