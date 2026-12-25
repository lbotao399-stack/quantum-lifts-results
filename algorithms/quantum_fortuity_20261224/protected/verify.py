"""Verify the broken-current classification at four colours."""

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
    import bridge
    import checks12
    import covariant
    import general
    import lower12
    import operators
    import pencil
    import primary
    import restored
    import singlet12

    tests = (
        covariant,
        general,
        operators,
        pencil,
        lower12,
        bridge,
        restored,
        singlet12,
        primary,
        checks12,
    )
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
            "Ten checks of the flavour orbit, the anomalous trace and the physical index passed."
        )
    if args.check:
        if out.getvalue() != (here / "receipt.txt").read_text():
            raise RuntimeError("Transcript mismatch")
        print("Full transcript matches receipt.txt")


if __name__ == "__main__":
    main()
