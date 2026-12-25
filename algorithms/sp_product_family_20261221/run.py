"""Rebuild both rank-five calculations without reading intermediates."""

from shared import HERE, ALG, FOUR, TRANSFER
from hashlib import sha256
from pathlib import Path
import os
import sys
import platform
import resource
import subprocess
import numpy
import scipy
import flint


def pins():
    import transpose  # noqa: F401

    files = {
        FOUR / "tape.cpp",
        TRANSFER / "paths.cpp",
        HERE / "forward.cpp",
        HERE / "relation.json",
        ALG
        / "sp4_discovery_20261204/certificates/sp4_classical_20261204/quotient.json.gz",
        ALG / "so11_window_20261220/data/so11.csv.gz",
    }
    for m in tuple(sys.modules.values()):
        p = getattr(m, "__file__", None)
        if p and Path(p).resolve().is_relative_to(ALG):
            files.add(Path(p).resolve())
    for p in sorted(files):
        print(sha256(p.read_bytes()).hexdigest(), p.relative_to(ALG))


def main():
    print(
        platform.system(),
        platform.machine(),
        platform.python_version(),
        flint.__version__,
        numpy.__version__,
        scipy.__version__,
    )
    print(
        subprocess.check_output(
            [os.environ.get("CXX", "c++"), "--version"], text=True
        ).splitlines()[0]
    )
    pins()
    env = dict(
        os.environ,
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONHASHSEED="0",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="2",
    )
    for cmd in ("skew.py", "marked.py", "contacts.py", "transpose.py", "adjacent.py"):
        print("running", cmd, flush=True)
        subprocess.run([sys.executable, "-Bu", cmd], cwd=HERE, env=env, check=True)
    t = resource.getrusage(resource.RUSAGE_CHILDREN)
    print(
        "children",
        round(t.ru_utime + t.ru_stime, 3),
        "CPU seconds",
        t.ru_maxrss,
        "maximum RSS",
    )
    print("verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
