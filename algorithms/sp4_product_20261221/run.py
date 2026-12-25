"""Cold proof run of the rank-four comparison. No precomputed local work arrays."""

from pathlib import Path
from hashlib import sha256
import os
import subprocess
import platform
import sys
import resource
import flint
import numpy
import scipy
from conventions import ROOT, ALG


def files():
    import terminal  # noqa: F401

    deps = set()
    for module in tuple(sys.modules.values()):
        path = getattr(module, "__file__", None)
        if path:
            p = Path(path).resolve()
            if p.is_relative_to(ALG) and p.suffix == ".py":
                deps.add(p)
    deps.update(ROOT.glob("*.py"))
    deps.update(
        [
            ROOT / "tape.cpp",
            ROOT / "product.json",
            ROOT / "cycles.json",
            ALG / "sp4_quantum_checkpoint_20261204/extended-rank.json",
            ALG
            / "sp4_discovery_20261204/certificates/sp4_classical_20261204/quotient.json.gz",
            ALG / "sp4_discovery_20261204/parent_certificates/step_04_parent.jsonl.gz",
            ALG / "so9_window_20261221/data/so9.csv.gz",
            ALG / "so9_window_20261221/data/so9.json.gz",
        ]
    )
    for p in sorted(deps):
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
    files()
    env = dict(
        os.environ,
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONHASHSEED="0",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="2",
    )
    for cmd in (
        "terminal.py",
        "ranks.py",
        "partners.py",
        "products.py",
        "identities.py --forward",
    ):
        print("running", cmd, flush=True)
        subprocess.run(
            [sys.executable, "-Bu", *cmd.split()], cwd=ROOT, env=env, check=True
        )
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
