"""Finite gaugings, derivative and product ranks, two-loop obstructions and index."""

import argparse
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from pathlib import Path
import sys


def anomaly():
    for name, n, charges in (
        ("common", 3, (-1, -1, -1)),
        ("opposite", 3, (-1, 1, 0)),
        ("combined", 6, (-2, -2, 1)),
    ):
        linear = sum(charges)
        cubic = sum(x**3 for x in charges)
        allowed = []
        # The linear colour anomaly and both spin conditions are periodic
        # in the number of colours modulo 6n. Test a complete period.
        for k in range(6 * n):
            ok = (
                2 * k * linear % n == 0
                and 2 * linear * (k * k - 1) % n == 0
                and (n * n + 3 * n + 2) * cubic * (k * k - 1) % (6 * n) == 0
            )
            assert ok == (name == "opposite" or k % 3 != 0)
            if ok:
                allowed.append(k)
        print(
            name,
            "Weyl charge sums",
            linear,
            cubic,
            "allowed residues mod",
            6 * n,
            len(allowed),
        )


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--check",
        action="store_true",
        help="compare the full transcript with receipt.txt",
    )
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    manifest = (here / "inputs.sha256").read_bytes()
    for line in manifest.decode().splitlines():
        digest, name = line.split("  ", 1)
        if sha256((here / name).read_bytes()).hexdigest() != digest:
            raise RuntimeError(name)
    sys.path.insert(1, str(here.parent))
    import centre
    import lower
    import products9
    import exchange18
    from census import clear

    out = StringIO() if args.check else sys.stdout
    with redirect_stdout(out):
        print(
            "Fixed files",
            len(manifest.splitlines()),
            sha256(manifest).hexdigest(),
            flush=True,
        )
        anomaly()
        lower.run()
        products9.run()
        clear()
        centre.run()
        clear()
        exchange18.run()
        print("All three finite gaugings and the index bounds passed.")
    if args.check:
        if out.getvalue() != (here / "receipt.txt").read_text():
            raise RuntimeError("Transcript mismatch")
        print("Full transcript matches receipt.txt")


if __name__ == "__main__":
    main()
