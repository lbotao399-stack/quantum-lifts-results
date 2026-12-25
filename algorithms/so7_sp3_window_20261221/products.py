"""Check deletion of the scalar quadratic on the one-pair identity classes."""

from pathlib import Path
from tempfile import TemporaryDirectory
import sys, os, shutil, hashlib
from compare import ROOT, SP, diagram, code, shape

sys.path.insert(0, str(SP))
from run import process, prepare, FRONT, OLD


def build():
    prepare()
    shutil.copyfile(OLD / "delete.hpp", "full_delete.hpp")
    for name in ("source", "products"):
        shutil.copyfile(
            (SP if name == "source" else ROOT) / (name + ".cpp"), name + ".cpp"
        )
    for f in sorted(
        list(Path.cwd().glob("*"))
        + [FRONT / "field.cpp", SP / "scalar.py", SP / "prepare.py"]
    ):
        print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name)
    flags = [os.environ.get("CXX", "c++"), "-std=c++20", "-O3", "-I", FRONT]
    libs = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
    process([*flags, "-c", FRONT / "field.cpp", "-o", "field.o"])
    for name in ("source", "products"):
        process([*flags, name + ".cpp", "field.o", "-lz", *libs, "-o", name])


def run(p):
    Path("scalar.tab").write_text(
        process([sys.executable, "-B", SP / "scalar.py", p, 14])
    )
    inputs = ["DCC", "DCBA", "CCBB", "DCCB", "EDD", "DDDA"]
    # Read all parent shapes, including the zero-dimensional ones.
    inputs += [
        code(t)
        for t in diagram(SP, "sp3")
        if sum(t) == 10
        and all(a <= b for a, b in zip(t, shape("DCCB") + (0,) * len(t)))
        and code(t) not in inputs
    ]
    process(["./source", "scalar.tab", 1, 4, "part" + p, *inputs])
    print(process(["./products", "scalar.tab", "part" + p]), end="")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as w:
        os.chdir(w)
        build()
        for p in ("251", "239"):
            run(p)
