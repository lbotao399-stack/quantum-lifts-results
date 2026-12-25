"""Check fixed inputs and replay all ranks, word solutions and gauge-letter probes."""

from hashlib import sha256
from pathlib import Path
import sys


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
    sys.path.insert(0, str(here.parent))
    import incident
    import quotient

    quotient.check()
    incident.check()
    print("All translation, product, vacuum and direct-action checks passed.")


if __name__ == "__main__":
    main()
