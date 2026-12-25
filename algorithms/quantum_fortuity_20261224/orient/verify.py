"""Reproduce the disconnected projection, the four-dimensional spin tests and the mode probes."""

from hashlib import sha256
from pathlib import Path

import edge
import macdonald
import probes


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
    macdonald.check()
    edge.check()
    probes.check()
    print("Passed the orientation, Macdonald and derivative checks.")


if __name__ == "__main__":
    main()
