"""Run the finite checks for multiplets, products and spectator jets."""

import sys
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions must be enabled.")

import flavour
import frames
import graph
import jets
import levels
import origin
import spin

base = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(base / "root_collision_20261224"))
sys.path.insert(0, str(base / "su3_lower_20261224"))
import walls  # noqa: E402
import dihedral  # noqa: E402


def run():
    origin.run()
    graph.run()
    frames.run()
    flavour.run()
    levels.run()
    jets.run()
    spin.run()
    print("Base comparison: first image, all species at limiting lengths.")
    assert walls.check(1, 3, 23) == (335, 13)
    assert walls.check(1, 3, 24) == (207, 0)
    for g in (4, 6):
        dihedral.orbit_test(g, 1, 3)
    print("Multiplets, products and jet tests passed.")


if __name__ == "__main__":
    run()
