"""Verify the two-step obstruction and the separated four-colour columns."""

import argparse
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from pathlib import Path
import sys


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--check", action="store_true", help="compare all output with receipt.txt"
    )
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    manifest = (here / "inputs.sha256").read_bytes()
    for line in manifest.decode().splitlines():
        digest, name = line.split("  ", 1)
        if sha256((here / name).read_bytes()).hexdigest() != digest:
            raise RuntimeError(name)
    sys.path.insert(1, str(here.parent))
    import channel
    import contour
    import current
    import low
    import partner

    tests = (contour, low, current, channel, partner)
    out = StringIO() if args.check else sys.stdout
    with redirect_stdout(out):
        print(
            "Fixed files",
            len(manifest.splitlines()),
            sha256(manifest).hexdigest(),
            flush=True,
        )
        for test in tests:
            print(test.__name__, flush=True)
            test.run()
        print(
            "Five checks of the residues, input spectra, current, rank map and partner passed."
        )
    if args.check:
        if out.getvalue() != (here / "receipt.txt").read_text():
            raise RuntimeError("Transcript mismatch")
        print("Full transcript matches receipt.txt")


if __name__ == "__main__":
    main()
