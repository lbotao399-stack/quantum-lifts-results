"""Reproduce the level-34 claims, running every test in an independent process."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def verify(name):
    script = HERE / (name + ".py")
    data = subprocess.check_output([sys.executable, "-Bu", script], cwd=HERE)
    want = script.with_suffix(".txt").read_bytes()
    if data != want:
        from difflib import unified_diff

        d = unified_diff(
            want.decode().splitlines(),
            data.decode().splitlines(),
            fromfile="registered",
            tofile="rebuilt",
            n=1,
        )
        raise ValueError(name + "\n" + "\n".join(list(d)[:60]))
    print(name, sha256(data).hexdigest(), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--matrices",
        action="store_true",
        help="also rebuild the complete orthogonal resolution",
    )
    parser.add_argument(
        "--short",
        action="store_true",
        help="use the recorded matrix and relation ranks",
    )
    options = parser.parse_args()
    if options.short and options.matrices:
        parser.error("choose --short or --matrices")
    if options.matrices:
        verify("matrices34")
    if not options.short:
        for s in ("arrows12", "relations34", "weakrelations"):
            verify(s)
    for s in (
        "open34",
        "states34",
        "marked34",
        "physical34",
        "contour34",
        "weights34",
        "review34",
    ):
        verify(s)
