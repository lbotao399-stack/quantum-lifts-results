"""Check the exact product and spectator calculations in fresh processes."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def verify(folder, tests):
    target = (HERE / folder / "checks.txt").read_bytes()
    blocks = []
    for test in tests:
        script = HERE / folder / (test + ".py")
        data = subprocess.check_output(
            [sys.executable, "-Bu", script], cwd=script.parent
        )
        blocks.append(data)
        assert target.startswith(b"".join(blocks)), script
        print(folder, test, sha256(data).hexdigest(), flush=True)
    assert target == b"".join(blocks), folder


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        action="store_true",
        help="rebuild the marked ranks and the adjacent maps",
    )
    options = parser.parse_args()
    verify("scalar", ["blocks", "fibres"])
    if options.full:
        subprocess.run([sys.executable, "-Bu", HERE / "descent/verify.py"], check=True)
        verify("mixed", ["sizes", "first", "product", "component"])
