"""Ranks in the symplectic identity complex with two scalar multipliers."""

from contextlib import redirect_stdout
from hashlib import sha256
import os
from pathlib import Path
from subprocess import PIPE
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
D = HERE.parents[1]
sys.path.insert(0, str(D / "mixed/line"))
import engine  # noqa: E402


def emit():
    engine.emit(
        "C", {4: [(t, 2) for t in ("IBBBB", "GBBBB", "EBBBB", "GBBB", "HBBBA", "IBBB")]}
    )


def run():
    with TemporaryDirectory() as w:
        root = Path(w).resolve()
        with (root / "table").open("w") as f, redirect_stdout(f):
            emit()
        engine.build(root)
        engine.run(
            os.environ.get("CXX", "c++"),
            "-std=c++20",
            "-O3",
            "-I",
            root,
            HERE / "products.cpp",
            root / "field.cpp",
            *engine.arrow.old.colour.LIB,
            "-o",
            root / "dressing",
            cwd=root,
        )
        for name in (
            "table",
            "matrices.cpp",
            "colour.cpp",
            "append.hpp",
            "on.hpp",
            "planes.hpp",
            "genuine.hpp",
            "open.hpp",
            "field.cpp",
            "field.hpp",
        ):
            print(name, sha256((root / name).read_bytes()).hexdigest())
        for p in (251, 239):
            with TemporaryDirectory(dir=root) as temp:
                v = engine.run(
                    root / "dressing", root / "table", str(p), cwd=temp, stdout=PIPE
                )
                rows = [
                    r
                    for r in v.stdout.splitlines()
                    if r.startswith(("terminal ", "sym ", "Sp4 "))
                ]
                assert rows == [
                    "terminal 3835",
                    "sym GBBB 49 14 6 5 1",
                    "sym EBBBB 55 16 5 4 1",
                    f"Sp4 {p} split 18364 products 1 2 2 3 4 4 gain 3 with primitive 4 total 4",
                ], rows
                print(*rows, sep="\n", flush=True)


if __name__ == "__main__":
    run()
