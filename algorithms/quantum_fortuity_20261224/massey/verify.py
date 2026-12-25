"""Check secondary products and both full spin multiplicities on pinned inputs."""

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
    import birth
    import contacts
    import fermat
    import konishi
    import spectrum
    import overlap
    from census import clear

    konishi.check()
    contacts.short()
    contacts.second()
    spectrum.count(contacts.first_examples())
    clear()
    fermat.leading(4)
    fermat.level14(4)
    birth.main()
    clear()
    overlap.check()
    print("All short pairs, full sectors and second-order tests passed.")


if __name__ == "__main__":
    main()
