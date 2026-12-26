"""Replay the additional source, dressing, direct and lower-candidate tests."""

from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Assertions required")

import extension
import dressing
import preceding

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "su3_lower_20261224"))
import direct  # noqa: E402


def run():
    extension.run()
    dressing.run()
    direct.run()
    preceding.run()
    print(
        "Short product checks passed. See duality_20261225/diagonal for the level 70 first image."
    )


if __name__ == "__main__":
    run()
