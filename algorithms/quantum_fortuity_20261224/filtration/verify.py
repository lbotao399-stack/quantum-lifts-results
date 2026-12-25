"""Check the evaluation and connecting maps before Laurent extension."""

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
    import lattices
    import prefixes

    if sys.argv[1:] == ["--ranks"]:
        prefixes.check()
    elif not sys.argv[1:]:
        lattices.check()
    else:
        raise SystemExit("usage: python3 -B filtration/verify.py [--ranks]")
    print("Regular comparison checks passed.")


if __name__ == "__main__":
    main()
