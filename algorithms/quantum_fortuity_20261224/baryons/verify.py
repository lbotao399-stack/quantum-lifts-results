"""Replay the SQCD calculations without any external project modules or data."""

from hashlib import sha256
from importlib import import_module
from pathlib import Path


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    here = Path(__file__).resolve().parent
    manifest = (here / "inputs.sha256").read_bytes()
    files = sorted(p for p in here.iterdir() if p.suffix in (".py", ".md"))
    actual = "".join(f"{sha256(p.read_bytes()).hexdigest()}  {p.name}\n" for p in files)
    if actual.encode() != manifest:
        raise RuntimeError("Input digest or file set differs")
    print("Fixed files", len(files), sha256(manifest).hexdigest(), flush=True)
    for name in (
        "integral",
        "modes",
        "primary",
        "projection",
        "gram",
        "poles",
        "gauging",
    ):
        print("Running", name, flush=True)
        module = import_module(name)
        assert Path(module.__file__).resolve().parent == here
        module.run()
    print("SQCD checks passed.")


if __name__ == "__main__":
    main()
