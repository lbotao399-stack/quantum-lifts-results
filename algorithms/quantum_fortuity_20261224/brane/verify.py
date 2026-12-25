"""Run all exact SU(3) leading-representative tests from a checkout."""

from hashlib import sha256
from pathlib import Path

import formal
import lowering
import pairing
import paths


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    here = Path(__file__).resolve().parent
    manifest = (here / "inputs.sha256").read_bytes()
    for line in manifest.decode().splitlines():
        digest, filename = line.split("  ", 1)
        assert sha256((here / filename).read_bytes()).hexdigest() == digest, filename
    print(
        "Three-colour tests", len(manifest.splitlines()), sha256(manifest).hexdigest()
    )
    formal.check()
    paths.check()
    pairing.check()
    lowering.check()
    print("Passed the three-colour direct-action tests.")


if __name__ == "__main__":
    main()
