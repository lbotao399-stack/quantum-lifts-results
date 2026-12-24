"""Run the finite tests of the polynomial comparison and the induced map."""

import argparse
from pathlib import Path

import bounds
import counts
import index_check
import pairing


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--bps",
        type=Path,
        help="pinned diagram repository's subject/physics/bps directory",
    )
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("enable assertions")
    bounds.run()
    dims = counts.run()
    index_check.run(dims, counts.series_by_length())
    pairing.run(args.bps)
    print("finite identities verified")


if __name__ == "__main__":
    main()
