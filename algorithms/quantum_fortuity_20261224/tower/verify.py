"""Recompute every finite test and check the recorded source manifest."""

from hashlib import sha256
from pathlib import Path

import gram
import poles
import schur_index


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    here = Path(__file__).resolve().parent
    manifest = (here / "inputs.sha256").read_bytes()
    for line in manifest.decode().splitlines():
        digest, name = line.split("  ", 1)
        if sha256((here / name).read_bytes()).hexdigest() != digest:
            raise RuntimeError(name)
    print(
        "Fixed files",
        len(manifest.splitlines()),
        sha256(manifest).hexdigest(),
        flush=True,
    )
    poles.check()
    indices = schur_index.check()
    gram.check(indices)
    print("All finite tower checks passed.")


if __name__ == "__main__":
    main()
