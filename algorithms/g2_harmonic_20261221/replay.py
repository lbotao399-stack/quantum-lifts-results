"""Rebuild the free Wick projection and the native G2 colour minor."""

import argparse
import hashlib
import os
import platform
from pathlib import Path
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
G2 = BASE / "g2_d2_20261219"
SOLVER = BASE / "su3_window_20261221"


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    if not __debug__ or os.getenv("PYTHONOPTIMIZE"):
        raise RuntimeError("Assertions are required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--scratch", type=Path, help="parent for a new temporary directory"
    )
    parser.add_argument(
        "--quick",
        action="store_true",
        help="use the recorded projection coefficients, skipping the normal rank",
    )
    args = parser.parse_args()
    pins = (HERE / "inputs.sha256").read_text().splitlines()
    for line in pins:
        h, p = line.split()
        assert digest(BASE / p) == h, p
    print("pinned inputs", len(pins), flush=True)
    import flint
    import numpy as np

    print(
        platform.system(),
        platform.machine(),
        platform.python_version(),
        "numpy",
        np.__version__,
        "python-flint",
        flint.__version__,
        flush=True,
    )
    sys.path.insert(0, str(G2))
    from verify import build

    with tempfile.TemporaryDirectory(dir=args.scratch) as tmp:
        d = Path(tmp).resolve()
        env = os.environ.copy()
        env.update(
            G2_WORK=str(d),
            PYTHONPATH=os.pathsep.join([str(G2), str(HERE), env.get("PYTHONPATH", "")]),
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            VECLIB_MAXIMUM_THREADS="2",
            PYTHONDONTWRITEBYTECODE="1",
        )

        def run(*cmd):
            t = time.monotonic()
            subprocess.run(cmd, cwd=HERE, check=True, env=env)
            print("elapsed seconds", round(time.monotonic() - t, 2), flush=True)

        build(d)
        sys.stdout.flush()
        py = [sys.executable, "-Bu"]
        run(*py, "-c", "from verify import arithmetic; arithmetic()")
        solution = d / "solution.bin"
        if args.quick:
            print("using stored coefficients, omitting the normal rank", flush=True)
            solution.write_bytes((HERE / "projection.i8").read_bytes())
        else:
            blas = (
                ["-framework", "Accelerate"]
                if sys.platform == "darwin"
                else ["-lopenblas"]
            )
            run(
                os.getenv("CXX", "c++"),
                "-O3",
                "-std=c++17",
                "-Wall",
                "-I",
                SOLVER,
                HERE / "normal.cpp",
                "-o",
                d / "normal",
                *blas,
            )
            run(*py, "form.py")
            run(d / "normal", d / "normal.bin", solution)
            (d / "normal.bin").unlink()
        assert solution.read_bytes() == (HERE / "projection.i8").read_bytes()
        print("projection coefficients", digest(solution), flush=True)
        run(*py, "harmonic.py")
        run(*py, "actual.py")
        print(
            "G2 j=36 radial Q0 Q2 test passed",
            "quick" if args.quick else "full",
            flush=True,
        )


if __name__ == "__main__":
    main()
