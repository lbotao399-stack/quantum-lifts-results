"""Verify the connected product bounds, stable basis and matter Gram."""

import argparse
import sys
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from pathlib import Path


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
    sys.path.insert(2, str(here.parent / "ward"))
    import columns
    import factor_spaces
    import joint
    import lower_factors
    import matter

    tests = (columns, factor_spaces, lower_factors, joint, matter)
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
        print("Connected product, large-colour and matter-norm checks passed.")
    if args.check:
        if out.getvalue() != (here / "receipt.txt").read_text():
            raise RuntimeError("Transcript mismatch")
        print("Full transcript matches receipt.txt")


if __name__ == "__main__":
    main()
