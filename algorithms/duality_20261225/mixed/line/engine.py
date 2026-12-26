"""Compile the signed colour operations with arbitrary intermediate Taylor strips."""

from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
import os
import sys
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
D = HERE.parents[1]
ALG = D.parent
H = ALG / "so7_sp3_mixed_20261223"
IDEAL = ALG / "so9_sp4_marked_20261221/ideal"
FRONT = ALG / "frontier_20261220"
sys.path.insert(0, str(D / "descent"))
import arrow  # noqa: E402
import prefix  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def run(*args, **kw):
    return subprocess.run(list(map(str, args)), check=True, text=True, **kw)


def emit(fam, pairs):
    ends = {}
    frames = {}
    for r, seq in sorted(pairs.items()):
        prefix.setup(r, fam)
        prefix.ends.cache_clear()
        out = StringIO()
        with redirect_stdout(out):
            prefix.make(
                fam,
                [
                    (t, y)
                    for t, x in seq
                    for y in (
                        range(sum(prefix.ids.code(t)) - x, sum(prefix.ids.code(t)) + 1)
                        if isinstance(x, int)
                        else x
                    )
                ],
            )
        a = out.getvalue().splitlines()
        n = int(a[0].split()[1])
        for row in a[1 : n + 1]:
            y = int(row.split()[0])
            ends.setdefault(y, row)
        for line in a[1 + n :]:
            t, c, k = line.split()
            assert frames.setdefault((t, c), k) == k
    print(fam, len(ends))
    for y in sorted(ends):
        print(ends[y])
    for (t, c), k in sorted(frames.items()):
        print(t, c, k)


def table(fam, kind):
    if kind == "source":
        assert fam == "B"
        emit(fam, {3: [("ECC", 1), ("FCCB", 2)]})
    elif kind == "routes":
        assert fam == "B"
        emit(
            fam,
            {
                3: [("FCCB", [12, 13])],
                2: [(t, [11, 12, 13]) for t in ("EBBBB", "ECBBA", "EDBB")],
                4: [("FECB", [15]), ("EDBBB", [14, 15])],
            },
        )
    elif kind == "main":
        emit(
            fam,
            {
                4: [("FECB", [14, 15]), ("EDBBB", 2)]
                + ([("FCCB", [13])] if fam == "B" else [("EBBBB", 2)])
            },
        )
    else:
        assert kind == "symbol"
        tags = {
            line.split()[-1] for line in (HERE / "paths.txt").read_text().splitlines()
        }
        emit(fam, {4: [("FECB", [14])] + [(tag, 0) for tag in sorted(tags)]})


def replace(d, name, pairs):
    p = d / name
    s = p.read_text()
    for a, b in pairs:
        assert s.count(a) == 1, (name, a)
        s = s.replace(a, b)
    p.write_text(s)


def build(d):
    for f in IDEAL.glob("*.cpp"):
        shutil.copyfile(f, d / f.name)
    for f in H.glob("*.hpp"):
        shutil.copyfile(f, d / f.name)
    for f in ("narrow.hpp", "planes.hpp"):
        shutil.copyfile(HERE.parent / f, d / f)
    for f in ("variation.hpp", "on.hpp"):
        (d / f).write_text(
            (H / "exact" / f).read_text().replace("Q ", "int ").replace(" Q>", " int>")
        )
    (d / "sym.hpp").write_text(
        (arrow.OLD / "profiles.cpp").read_text().split("int main(")[0]
    )
    (d / "genuine.hpp").write_text(
        (HERE.parent / "component.cpp")
        .read_text()
        .split("Mat coordinates(")[0]
        .split('#include "planes.hpp"')[-1]
    )
    replace(d, "append.hpp", [("if (t[0] >= 8)", "if (t[0] >= 10)")])
    replace(
        d,
        "matrices.cpp",
        [
            ("int angular(", "Shape cutshape;\nint angular("),
            (
                "using Tag = tuple<Step, Step, int, int, int>;",
                "using Tag = tuple<Step, Step, int, int, int, Shape>;",
            ),
            ("job.kind, surplus});", "job.kind, surplus, cutshape});"),
            (
                "  assert(horizontal(r, V)",
                "  if (!cutshape.empty()) r = cutshape;\n  assert(horizontal(r, V)",
            ),
            ("int triple_sign", '#include "narrow.hpp"\nint triple_sign'),
            (
                "if (transpose) {",
                "if(project_block(M,input,v,i,h))return;\n  if (transpose) {",
            ),
            (
                "Mat M(transpose ? x.n : y.n, transpose ? y.n : x.n);",
                "Mat M=result_matrix(y.n,x.n,transpose);",
            ),
        ],
    )
    replace(d, "colour.cpp", [("if (a[0] < 10)", "if (t[0] >= 10 && a[0] < 10)")])
    for fn in ("paths.hpp", "field.cpp", "field.hpp"):
        shutil.copyfile(FRONT / fn, d / fn)
    replace(
        d,
        "field.hpp",
        [
            (
                "P == 251 ? x % 251 : x % 239",
                "P == 251 ? x % 251 : P == 239 ? x % 239 : x % P",
            )
        ],
    )
    (d / "angular.hpp").write_text(
        (FRONT / "slots.cpp").read_text().split("void read_tables(")[0]
        + "int ntab("
        + (FRONT / "slots.cpp").read_text().split("int ntab(", 1)[1]
    )
    (d / "open.hpp").write_text(
        (FRONT / "prefix.cpp")
        .read_text()
        .split("Mat single2(")[0]
        .replace("links[c][b]", "paircol(c,b)")
    )
    for k in ("source", "routes", "product"):
        run(
            os.environ.get("CXX", "c++"),
            "-std=c++20",
            "-O3",
            "-I",
            d,
            HERE / (k + ".cpp"),
            d / "field.cpp",
            *arrow.old.colour.LIB,
            "-o",
            d / k,
            cwd=d,
        )


def tables(d):
    for fam in "BC":
        for kind in (["source", "routes"] if fam == "B" else []) + ["main", "symbol"]:
            with (d / (fam + kind)).open("w") as f:
                run(sys.executable, "-B", __file__, fam, kind, stdout=f)


if __name__ == "__main__":
    table(*sys.argv[1:])
