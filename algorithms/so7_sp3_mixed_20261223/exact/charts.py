"""Evaluate the universal and diagonal coordinates of the mixed products."""

import shutil, sys
from pathlib import Path
from build import ALG, OLD, HERE, run, compile, rbuild, patch, digest


def planes():
    rbuild.adapt()
    for f in ("field.hpp", "den.hpp"):
        shutil.copyfile(Path("..") / f, f)
    for f in ("assembly.py", "planes.cpp", "variation.cpp"):
        shutil.copyfile(OLD / "planes" / f, f)
    shutil.copyfile(HERE / "probe.hpp", "probe.hpp")
    p = Path("rank.hpp")
    p.write_text("#pragma once\n" + p.read_text())
    patch("planes.patch")
    compile("planes")
    for n in ("source", "pick", "r6", "r3"):
        Path(n).mkdir()
    for w in ("6", "3"):
        with open("w" + w, "w") as f:
            run(sys.executable, "-B", "assembly.py", w, "0", ALG, stdout=f)
        with open("l" + w, "w") as f:
            run("../planes", "../w" + w, cwd="r" + w, stdout=f)
        print("planes", w, digest("w" + w), digest("pow" + w), flush=True)


if __name__ == "__main__":
    planes()
