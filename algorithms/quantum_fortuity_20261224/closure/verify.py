"""Reproduce the closure tests with the two published data members as the only inputs."""

from hashlib import sha256
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    manifest = (HERE / "inputs.sha256").read_bytes()
    for line in manifest.decode().splitlines():
        digest, name = line.split("  ", 1)
        assert sha256((HERE / name).read_bytes()).hexdigest() == digest
    print(
        "Closure inputs",
        len(manifest.splitlines()),
        sha256(manifest).hexdigest(),
        flush=True,
    )
    for program in ("detector", "fans", "orders", "harmonic", "three"):
        subprocess.run(
            [sys.executable, "-Bu", HERE / (program + ".py")], cwd=HERE, check=True
        )
    print("Passed all closure checks.")


if __name__ == "__main__":
    main()
