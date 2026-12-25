"""Reproduce the finite checks in the Schur-sector argument."""

from hashlib import sha256
from pathlib import Path

import current
import photon
import weyl


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    here = Path(__file__).resolve().parent
    manifest = (here / "inputs.sha256").read_bytes()
    for line in manifest.decode().splitlines():
        digest, name = line.split("  ", 1)
        assert sha256((here / name).read_bytes()).hexdigest() == digest, name
    print(
        "Schur inputs",
        len(manifest.splitlines()),
        sha256(manifest).hexdigest(),
        flush=True,
    )
    current.check()
    photon.check()
    weyl.check()
    print("Passed the Schur checks.")


if __name__ == "__main__":
    main()
