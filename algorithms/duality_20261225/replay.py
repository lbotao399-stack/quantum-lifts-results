"""Run the unbounded comparison from fresh Python processes. Enable assertions."""

import os
import subprocess
import sys
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "window" / "checks.txt"
PLANES = HERE / "window" / "planes.txt"
SUPPORT = HERE / "support" / "checks.txt"
TESTS = {
    RECEIPT: [
        "window/" + s + ".py"
        for s in (
            "charges",
            "resolution",
            "forcing",
            "spectrum",
            "range_check",
            "positions",
            "scalars",
            "primitive",
            "collision",
            "four_rows",
        )
    ],
    PLANES: ["window/jets.py", "window/jets.py --independent"],
    SUPPORT: [
        "support/character.py",
        "support/lifts.py",
        "support/planes.py",
        "support/planes.py --reverse",
    ],
}


def part(command, data):
    return f"python3 -B {command}\nsha256 {sha256(data).hexdigest()}\n".encode() + data


def check(file):
    body = bytearray()
    for command in TESTS[file]:
        p, *options = command.split()
        print(command, flush=True)
        data = subprocess.check_output(
            [sys.executable, "-B", HERE / p, *options], cwd=HERE
        )
        if body:
            body += b"\n"
        body += part(command, data)
        assert file.read_bytes().startswith(body), f"output differs at {command}"
    assert file.read_bytes() == body
    print(file.relative_to(HERE), sha256(body).hexdigest(), flush=True)


def main():
    for key in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"]:
        os.environ[key] = "1"
    if sys.argv[1:] != ["--matrices"]:
        for path in TESTS:
            check(path)
    if sys.argv[1:] in (["--matrices"], ["--full"]):
        subprocess.run(
            [sys.executable, "-B", "-u", HERE / "window/matrices.py"],
            cwd=HERE,
            check=True,
        )
    print("all requested comparisons passed")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--matrices"], ["--full"]):
        raise RuntimeError("enable assertions, optionally --matrices or --full")
    main()
