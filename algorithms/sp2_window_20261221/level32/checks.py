"""Extend the parent page, compact-weight and protected-word checks by one level."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import os, shutil, subprocess, sys

HERE = Path(__file__).resolve().parent


def check(work, mode):
    env = dict(os.environ, PARENT=str(HERE.parent), DATA32=str(HERE / "data"))
    for k in ("PYTHONPATH", "PYTHONOPTIMIZE"):
        env.pop(k, None)
    files = ["pages.py", "physical.py", "plane_check.py", "relations.py"]
    for f in [
        HERE / "checks.py",
        HERE / "level.patch",
        *(HERE.parent / s for s in files),
    ]:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(HERE.parent))
    for name in files:
        shutil.copy(HERE.parent / name, work / name)
    subprocess.run(
        ["patch", "-s", "-p0", "-i", HERE / "level.patch"], check=True, cwd=work
    )
    for f in files:
        print(f, sha256((work / f).read_bytes()).hexdigest())
    for f in files[2:3] if mode == "--planes" else files[:2]:
        subprocess.run(
            [sys.executable, "-Bu", f, *([mode] if mode == "--record" else [])],
            cwd=work,
            env=env,
            check=True,
        )
    print("ALL LEVEL-32 CHECKS IN THIS RUN PASSED")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--planes"]):
        raise ValueError()
    with TemporaryDirectory() as name:
        check(Path(name).resolve(), sys.argv[1] if len(sys.argv) > 1 else "")
