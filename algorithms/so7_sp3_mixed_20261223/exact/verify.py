"""Rebuild the marked bases and solve the coupled equations from the cochain data."""

import gzip
import os
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from build import base, digest, HERE
from cochains import exported, TAGS
import basis, charts, coordinates, average


def expand():
    for g in "BC":
        Path(g).mkdir()
    for t in TAGS:
        a = gzip.decompress((HERE / "data" / "B" / (t + ".labels.gz")).read_bytes())
        for g in "BC":
            Path(g, t + ".labels").write_bytes(a)
    for name in exported():
        Path(name).write_bytes(
            gzip.decompress((HERE / "data" / (name + ".gz")).read_bytes())
        )


def plane():
    base()
    Path("plane").mkdir()
    os.chdir("plane")
    shutil.copyfile("../B/low-labels", "DCCB.in")
    for tag in TAGS:
        shutil.copyfile("../B/" + tag + ".labels", tag + ".in")
    charts.planes()
    average.check()
    for tag in TAGS:
        basis.charts(tag)
    assert len(basis.records()) == 67


def solution():
    import scope

    coordinates.run()
    scope.check()
    for name in [
        "recipes.json",
        *(t + s for t in TAGS for s in [".last", ".quot"]),
        "solution",
    ]:
        assert Path(name).read_bytes() == (HERE / "results" / name).read_bytes()
        print(digest(name), name)
    print("all exact coordinates agree", flush=True)


def run(independent):
    with TemporaryDirectory() as tmp:
        w = Path(tmp).resolve()
        os.chdir(w)
        expand()
        plane()
        solution()
        if independent:
            from compare_bases import review

            d = w / "modular"
            d.mkdir()
            review(d)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--independent"]):
        raise ValueError
    run(bool(sys.argv[1:]))
