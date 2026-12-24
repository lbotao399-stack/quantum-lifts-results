"""Replay the source, diagonal, rank and direct-term checks."""

import sys
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions must be enabled.")

import source
import diagonal
import threshold

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "su3_lower_20261224"))
import direct  # noqa: E402
import walls  # noqa: E402


def run():
    source.run()
    threshold.run()
    direct.run()
    assert walls.check(1, 3, 23) == (335, 13)
    assert walls.check(1, 3, 24) == (207, 0)
    diagonal.run()
    print("Three-colour endpoint checks passed.")


if __name__ == "__main__":
    run()
