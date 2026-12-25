"""Run the rank-four instance of the symplectic resolution in an isolated directory."""

from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib
import os
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT.parent / "sp3_window_20261221"

if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--audit"]):
        raise ValueError("enable assertions and use only --record or --audit")
    with TemporaryDirectory() as d:
        for src in sorted([*SOURCE.glob("*.py"), *SOURCE.glob("*.cpp")]):
            shutil.copy(src, d)
        for path in [ROOT / "run.py", ROOT / "rank4.patch"]:
            print(path.name, hashlib.sha256(path.read_bytes()).hexdigest())
        subprocess.run(
            ["patch", "-s", "-p0", "-i", ROOT / "rank4.patch"], cwd=d, check=True
        )
        mode = (
            ["-S", "audit.py"] if "--audit" in sys.argv else ["run.py", *sys.argv[1:]]
        )
        subprocess.run(
            [sys.executable, "-Bu", *mode],
            cwd=d,
            env=dict(os.environ, RANK_FOUR_INPUT=str(ROOT)),
            check=True,
        )
