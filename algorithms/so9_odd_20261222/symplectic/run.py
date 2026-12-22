"""Rebuild the symplectic ideal through degree seventeen and test the specified rows."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import os, shutil, subprocess, sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
PREV = BASE / "sp4_33_20261221"
SOURCE = BASE / "sp3_window_20261221"


def replay(d, mode):
    patches = (
        BASE / "sp4_window_20261221/rank4.patch",
        PREV / "level33.patch",
        HERE / "level34.patch",
    )
    files = [
        *SOURCE.glob("*.py"),
        *SOURCE.glob("*.cpp"),
        *[
            PREV / x
            for x in ("verify_extra.py", "select.cpp", "quadratic.cpp", "transfer.cpp")
        ],
        *[
            HERE / x
            for x in (
                "oddcheck.py",
                "input.hpp",
                "two.py",
                "rotate.cpp",
                "products.cpp",
                "hooks.py",
                "whole.py",
                "quartic.py",
            )
        ],
    ]
    for p in [
        Path(__file__).resolve(),
        *patches,
        *sorted(files),
        PREV / "data/sp4.json.gz",
        PREV / "data/sp4.csv.gz",
        BASE / "so9_window_20261221/mixed.cpp",
        HERE / "cartan.txt",
        BASE / "su_windows_20261220/aggregate.py",
        BASE / "so9_window_20261221/data/so9.json.gz",
    ]:
        print(sha256(p.read_bytes()).hexdigest(), p.relative_to(BASE))
    for p in files:
        shutil.copyfile(p, d / p.name)
    for p in patches:
        subprocess.run(["patch", "-s", "-p0", "-i", p], cwd=d, check=True)
    env = dict(os.environ, RANK_FOUR_INPUT=str(PREV), WINDOW_OUTPUT=str(HERE))
    args = ["-BS", "audit.py"] if mode == ["--audit"] else ["-Bu", "run.py", *mode]
    subprocess.run([sys.executable, *args], cwd=d, env=env, check=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--audit"]):
        raise ValueError("enable assertions, optionally --record or --audit")
    with TemporaryDirectory() as d:
        replay(Path(d), sys.argv[1:])
