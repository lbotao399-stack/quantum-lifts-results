"""Check the positive SU(3) singlet first differential in the whole signed sector."""

import argparse
from contextlib import redirect_stdout
import gzip
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from primaries.verify import (  # noqa: E402
    BASE,
    CXX,
    LIB,
    PY,
    WINDOW,
    build36,
    c,
    call,
    historical,
    make_table,
    sha,
    shape,
    tables,
)

if not __debug__:
    raise RuntimeError("enable assertions")


def casimir():
    # The table builder orders vertices by distance and then by Dynkin labels.
    tables.setup("SU3", 42, 251)
    b = tables.b
    dist = {b.I: 0}
    for i in range(10):
        for u, d in list(dist.items()):
            if d == i:
                for v, _ in b.step(u):
                    dist.setdefault(v, i + 1)
    values = []
    for x, y in sorted(dist, key=lambda t: (dist[t], t)):
        if x >= y:
            values.extend([x * x + x * y + y * y + 3 * (x + y)] * (1 + (x == y)))
    assert len(values) == 47
    return "".join(f"{v}\n" for v in values)


def build(w):
    build36.build(w)
    d = w / "combined"
    # Reuse the signed split and panel code. Only keep the factors during
    # the final augmented pass. The independent check has no pivot input.
    src = (w / "bounds.cpp").read_text().split("int main(")[0]
    edits = [
        ('#include "solve.cpp"', '#include "fan.hpp"\n#include "../solve.cpp"'),
        ('#include "spill.inc"', '#include "reverse.hpp"\n#include "spill.inc"'),
        (
            "g.kernel = F.kernel();",
            "g.kernel = F.kernel();\n        if(recording)recording->save(g,std::move(F));",
        ),
        (
            "L = Factor();",
            "if(recording)recording->finish(loose,std::move(L));\n      L = Factor();",
        ),
    ]
    for a, b in edits:
        assert src.count(a) == 1
        src = src.replace(a, b)
    (d / "cut.hpp").write_text(src)
    # Allow both factorizations on the same colour frames.
    s = (w / "endpoints.cpp").read_text()
    assert s.count("if (mult < len(w))") == 1
    (d / "memo.cpp").write_text(
        s.replace("if (mult < len(w))", "if (factor_runs && mult < len(w))")
    )
    shutil.copyfile(WINDOW.parent / "su3_d1_20261221/fan.hpp", d / "fan.hpp")
    for filename in ("first.cpp", "section.hpp", "reverse.hpp", "repack.hpp"):
        shutil.copyfile(HERE / filename, d / filename)
    call(
        d,
        [
            CXX,
            "-std=c++17",
            "-O3",
            "-Wall",
            "-I",
            HERE,
            "-I",
            WINDOW / "level35",
            "-I",
            WINDOW / "level34",
            "-I",
            BASE,
            "first.cpp",
            "rank.cpp",
            "memo.cpp",
            w / "prefix.o",
            *LIB,
            "-o",
            w / "first",
        ],
    )


def adjacent(w, d):
    prior = historical()
    for s, n in [
        ("FEEA", 1),
        ("EEEA", 0),
        ("FEDA", 0),
        ("FEE", 0),
        ("EEEB", 0),
        ("FEDB", 2),
    ]:
        assert prior[s]["opposite"][11] == n
    diag = w / "diagonal"
    diag.mkdir()
    with redirect_stdout(sys.stderr):
        call(diag, [*PY, BASE / "cartan.py", "table", "FFFB"])
        call(diag, [w / "cartan", "table"], "log")
    lower = {}
    for line in (diag / "log").read_text().splitlines():
        a = line.split()
        if not a or a[0] not in ("FEEB", "FFFB"):
            continue
        for part in a[1:]:
            y, rank = part.split(":")
            lower[a[0], int(y)] = int(rank.split("/")[0])
    assert (lower["FFFB", 10], lower["FEEB", 10], lower["FEEB", 12]) == (4, 59, 21)
    print("Cartan at FFFB 10, FEEB 10 and FEEB 12", 4, 59, 21)
    # The next FEEB minor (150341) is also computed in the triplet replay.
    for tag, expected in [
        ("FEEB", [41094, 104045, 59, 157699, 4, 150341, 21]),
        ("FFFB", [16608, 70893, 4, 177066, 2]),
    ]:
        y = 12 if tag == "FEEB" else 11
        with redirect_stdout(sys.stderr):
            call(
                d,
                [w / "signed", "table", tag],
                tag,
                SIGN_ONLY="0",
                LAST_Y=str(y),
                STREAM="11500",
                KEEP="580",
                CHUNK="1344",
            )
        (line,) = [
            s for s in (d / tag).read_text().splitlines() if s.startswith("row ")
        ]
        a = line.split(" elapsed")[0].split()
        assert a[:3] == ["row", tag, "0"]
        entries = list(map(int, a[3:]))
        assert len(entries) == 2 * (y + 1) and min(entries) >= 0
        counts = c.cochains(3, shape(tag))
        for j in range(y + 1):
            inc = entries[2 * j - 2] if j else 0
            out, h = entries[2 * j : 2 * j + 2]
            assert counts[j][0] == inc + out + h
            if j >= 10:
                print(tag, j, counts[j][0], inc, out, h)
        assert [entries[18]] + entries[20:] == expected
    assert 4 - (0 + 2 + 1) == 1
    assert 247961 - 70893 - 2 == 177066


def run(compare, regenerate):
    with TemporaryDirectory() as tmp:
        w = Path(tmp).resolve()
        with redirect_stdout(sys.stderr):
            build(w)
        d = w / "251"
        d.mkdir()
        make_table(d / "table", 251)
        print("signed table", sha(d / "table"))
        (d / "casimir").write_text(casimir())
        for fname, folder in [
            ("GGG.cycles", HERE.parent / "primaries/data"),
            ("FFFB.dual", HERE),
        ]:
            path = d / fname
            path.write_bytes(gzip.decompress((folder / (fname + ".gz")).read_bytes()))
            print(fname, sha(path))

        def launch(mode):
            with redirect_stdout(sys.stderr):
                call(d, [w / "first", mode], mode, ALLROWS="1")
            for row in (d / mode).read_text().splitlines():
                if not row.startswith(
                    ("section ", "repacked ", "transpose ", "auxiliary ")
                ):
                    print(row)

        launch("action")
        print("action", sha(d / "action.bin"))
        launch("check")
        if compare:
            launch("compare")
        adjacent(w, d)
        if regenerate:
            launch("regenerate")
        print("positive charge conjugation, length 12, rank 1 on three singlets")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument(
        "--compare",
        action="store_true",
        help="also compute all three columns without grouping equal runs",
    )
    p.add_argument(
        "--regenerate",
        action="store_true",
        help="solve a second time for a detecting functional from the unaugmented input and the three images",
    )
    args = p.parse_args()
    run(args.compare, args.regenerate)
