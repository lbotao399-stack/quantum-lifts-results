"""Check the two manifests and rerun all three SU(8) sectors from trace words."""

import hashlib
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PARENT = "1d0f9bec3d582bc919f1f4d8d8326da97e2526a0ff5ea51ba6f208b17f87d16b"


def pins(path):
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if path.parent != HERE:
        assert digest == PARENT
    for line in data.decode().splitlines():
        key, name = line.split("  ", 1)
        src = ROOT / name
        raw = (
            src.read_bytes()
            if src.is_file()
            else subprocess.check_output(["git", "show", "HEAD:" + name], cwd=ROOT)
        )
        assert hashlib.sha256(raw).hexdigest() == key, name
    print("Pinned files", len(data.splitlines()), "manifest", digest, flush=True)


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    pins(HERE.parent / "inputs.sha256")
    pins(HERE / "inputs.sha256")
    env = dict(
        os.environ,
        PYTHONHASHSEED="0",
        PYTHONDONTWRITEBYTECODE="1",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        OMP_NUM_THREADS="1",
        PYTHONPATH=str(HERE.parent),
    )
    sectors = ("mixed", "even", "odd")
    for key in sys.argv[1:] or sectors:
        if key not in sectors:
            raise ValueError(key)
        subprocess.run(
            [sys.executable, "-Bu", HERE / "eight.py", key],
            check=True,
            cwd=HERE,
            env=env,
        )
    print("Passed", len(sys.argv[1:] or sectors), "sector checks.", flush=True)


if __name__ == "__main__":
    main()
