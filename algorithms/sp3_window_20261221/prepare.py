"""Reuse the common Young frames, slot operations and section reader."""

from pathlib import Path
import shutil

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "so11_window_20261220"


def prepare():
    def read(name):
        return (OLD / (name + ".hpp")).read_text()

    def make(name, s):
        (Path(name + ".hpp")).write_text(s)

    for n in ["disk.hpp", "splitflow.hpp"]:
        shutil.copyfile(OLD / n, n)
    s = read("core").replace("G[64]", "G[126]").replace("rules[4][64]", "rules[5][126]")
    s = s.replace("len(t.s) > 3)", "len(t.s) > 1 + 2*J(7))")
    s = s.replace(
        "Grade grade(const State &t, int p, int n = 12) {",
        "int threshold;\nGrade grade(const State &t, int p, int n = -1) {\n  if (n<0) n=threshold;",
    )
    assert "int threshold;" in s and "2*J(7)" in s
    make("core", s)
    s = read("hook")
    make("hook", s[: s.index("int spinfactor")] + s[s.index("int hs(") :])
    make("insert", read("insert").split("struct Loop")[0])
    s = read("delete")
    make(
        "delete",
        s[: s.index("map<Part, Poly> differentiate")]
        + s[s.index("Mat rowstack(") : s.index("Mat deletion(")],
    )
    make(
        "deform",
        read("deform")
        .split("void testclass(")[0]
        .replace("insertion[64]", "insertion[126]"),
    )
