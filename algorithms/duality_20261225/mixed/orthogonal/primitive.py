"""Rebuild the orthogonal source and test its physical first differential."""

from contextlib import redirect_stdout
from tempfile import TemporaryDirectory
from pathlib import Path
import os
import shutil
import sys

HERE = Path(__file__).resolve().parent
LINE = HERE.parent / "line"
sys.path.insert(0, str(LINE))
import engine  # noqa: E402

sys.path.insert(0, str(engine.H / "exact"))
import build  # noqa: E402


def source(d):
    build.base()
    engine.replace(
        d,
        "colour.cpp",
        [
            ("sp ? c - 6 : c - 7", "sp ? c - 8 : c - 9"),
            ("a[0] < 8 && t[0] >= 8", "a[0] < 10 && t[0] >= 10"),
        ],
    )
    engine.replace(d, "append.hpp", [("t[0] >= 8", "t[0] >= 10")])
    # Same determinant and variation as in the modular column calculation.
    shutil.copyfile(LINE / "source.cpp", d / "source.cpp")
    engine.replace(
        d,
        "source.cpp",
        [
            ("-centre(9 * inv(7))", "-Q(9, 7)"),
            ("centre(9 * inv(7))", "Q(9, 7)"),
        ],
    )
    p = d / "source.cpp"
    p.write_text(p.read_text().replace('dump("', 'qdump("'))
    shutil.copyfile(HERE / "first.cpp", d / "first.cpp")
    term = (engine.arrow.OLD / "profiles.cpp").read_text()
    h = term[term.index("struct Terminal {") : term.index("const Terminal &high(")]
    (d / "planes.hpp").write_text(h + (HERE.parent / "planes.hpp").read_text())
    engine.replace(
        d,
        "planes.hpp",
        [
            (
                "int w) {\n          int m = correlation",
                "Q w) {\n          Q m = correlation",
            ),
            (
                "int w) {\n                      int m = correlation",
                "Q w) {\n                      Q m = correlation",
            ),
        ],
    )


def verify(d):
    os.chdir(d)
    source(d)
    work = d / "B"
    work.mkdir()
    for name in ("source", "first"):
        with (d / "table").open("w") as f, redirect_stdout(f):
            if name == "source":
                engine.table("B", "source")
            else:
                engine.emit("B", {2: [("EBBBB", [12, 13])], 3: [("FCCB", [12, 13])]})
        build.compile(name)
        print(name, build.digest("table"), flush=True)
        result = engine.run(d / name, d / "table", cwd=work, stdout=-1)
        for line in result.stdout.splitlines():
            if line.startswith(
                ("orthogonal ", "angular ", "low ", "split ", "universal ", "first ")
            ):
                print(line, flush=True)


if __name__ == "__main__":
    old = Path.cwd()
    with TemporaryDirectory() as tmp:
        try:
            verify(Path(tmp).resolve())
        finally:
            os.chdir(old)
