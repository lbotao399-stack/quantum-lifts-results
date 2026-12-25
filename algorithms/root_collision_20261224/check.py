"""Replay the finite checks for the root-hyperplane construction."""

from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("This replay requires assertions.")

import degrees
import dihedral
import roots

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "su3_lower_20261224"))
import direct  # noqa: E402


def run():
    roots.run()
    degrees.run()
    dihedral.run()
    direct.run()
    print("Root hyperplanes: finite checks passed.")


if __name__ == "__main__":
    run()
