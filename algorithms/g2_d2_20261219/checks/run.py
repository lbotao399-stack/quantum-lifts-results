"""Extra component, transpose, adjacent-source and multiplet checks."""

import hashlib
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from verify import build


def main():
    if not __debug__:
        raise RuntimeError("Assertions are required")
    for f in sorted(HERE.glob("*.py")):
        print(
            hashlib.sha256(f.read_bytes()).hexdigest(), "checks/" + f.name, flush=True
        )
    with tempfile.TemporaryDirectory(suffix=".nosync") as tmp:
        d = Path(tmp).resolve()
        build(d)
        env = dict(os.environ, PYTHONPATH=str(ROOT), G2_WORK=str(d))
        for name in ("components", "dual", "source11", "multiplet"):
            subprocess.run(
                [sys.executable, "-B", "-u", str(HERE / (name + ".py"))],
                check=True,
                env=env,
            )
    print("ADDITIONAL CHECKS PASSED")


if __name__ == "__main__":
    main()
