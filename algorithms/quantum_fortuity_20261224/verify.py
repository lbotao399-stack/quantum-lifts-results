"""Check pinned inputs, then replay the calculations serially in fresh processes."""

import hashlib
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PROGRAMS = (
    "weights",
    "hook",
    "blocks",
    "visible",
    "threshold",
    "survivors",
    "cartans",
    "pairs",
    "so_hl",
    "mesons",
    "leigh",
    "cayley",
    "directions",
    "couplings",
    "arcs",
    "fermat",
    "ranks",
    "fan",
    "singlets",
    "flavours",
    "birth",
    "census",
    "colour18",
    "powers18",
    "third22",
    "birth22",
    "index18",
    "primary18",
    "cusp",
    "support",
    "contrast",
)


def pins():
    data = (HERE / "inputs.sha256").read_bytes()
    for line in data.decode().splitlines():
        key, name = line.split("  ", 1)
        path = ROOT / name
        content = (
            path.read_bytes()
            if path.is_file()
            else subprocess.check_output(["git", "show", "HEAD:" + name], cwd=ROOT)
        )
        assert hashlib.sha256(content).hexdigest() == key, name
    print(
        "Pinned files",
        len(data.splitlines()),
        "manifest",
        hashlib.sha256(data).hexdigest(),
        flush=True,
    )


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    pins()
    env = dict(
        os.environ,
        VECLIB_MAXIMUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONHASHSEED="0",
    )
    for name in PROGRAMS:
        print("Checking", name, flush=True)
        subprocess.run(
            [sys.executable, "-Bu", HERE / (name + ".py")],
            cwd=HERE,
            env=env,
            check=True,
        )
    print(
        "Passed",
        len(PROGRAMS),
        "checks. The longer relation replay has a separate receipt.",
    )


if __name__ == "__main__":
    main()
