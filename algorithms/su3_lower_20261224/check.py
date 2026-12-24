"""Reproduce the lower three-colour bounds, source count and row transfer."""

from argparse import ArgumentParser
from pathlib import Path
import direct
import shifts
import walls
import pairing


def main():
    parser = ArgumentParser()
    parser.add_argument("--bps", type=Path, help="pinned published BPS directory")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("assertions must be enabled")
    shifts.run()
    direct.run()
    pairing.run(args.bps)
    raw = 8 * 247726080
    assert raw == 1981808640 and 324**2 * raw == 208042343792640
    print(
        "lower example, restricted leading coefficient 1, direct and iterated pairing:",
        0,
        raw,
    )
    walls.run()
    print("three-colour lower degree checks passed")


if __name__ == "__main__":
    main()
