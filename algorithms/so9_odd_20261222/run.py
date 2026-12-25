"""Reproduce the source bound and three product tests at level 34."""

import gzip
import hashlib
import json
import os
import sys
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
EARLY = ROOT.parent / "so9_sp4_window_20261221"
LATE = ROOT.parent / "so9_sp4_33_20261221"
sys.path.insert(0, str(EARLY))
from probes import nine

TABLE = nine.ROOT / "data/so9.json.gz"
if not __debug__:
    raise RuntimeError("enable assertions")


def stage():
    nine.ENV["PYTHONPATH"] = str(Path.cwd())
    os.environ["CHARACTERS"] = str(nine.CHAR)
    for f in nine.SOURCES:
        copyfile(f, f.name)
    nine.call(["patch", "-s", "-p0", "-i", nine.ROOT / "so9.patch"])
    for name in ("cache", "group"):
        nine.call(["patch", "-s", "-p0", "-i", ROOT / (name + ".patch")])
    for f in (
        "rank.cpp",
        "group.hpp",
        "backward.hpp",
        "exchange.hpp",
        "drop.cpp",
        "products.cpp",
    ):
        copyfile(ROOT / f, f)
    Path("paths2.hpp").write_text(
        (nine.ROOT / "mixed.cpp").read_text().split("struct Lifted {")[0]
    )
    Path("lower.hpp").write_text(
        (EARLY / "probes.cpp").read_text().split("void test(")[0]
    )
    z = (LATE / "probes.cpp").read_text()
    assert z.count("assert(M.n - K.n == rows);") == 1
    z = (
        z[: z.index("  for (string n :")]
        + """  check(part("DDBB"));
  test(part("EDBBB"));
}
"""
    )
    z = z.replace("assert(M.n - K.n == rows);", "assert(rows==14 && M.n-K.n==13);")
    z = z.replace('<< M.n << " " << rows', '<< M.n << " " << M.n-K.n')
    Path("end.cpp").write_text(z)
    for f in [
        ROOT / "run.py",
        TABLE,
        nine.ROOT / "run.py",
        nine.FRONT / "field.hpp",
        nine.FRONT / "field.cpp",
        nine.FRONT / "slots.cpp",
        nine.FRONT / "paths.hpp",
        nine.CHAR / "characters.py",
        *sorted(Path.cwd().glob("*.hpp")),
        *[
            Path(x + ".cpp")
            for x in ["base", "rank", "ident", "drop", "products", "end"]
        ],
        *[Path(x + ".py") for x in ["local", "loop", "insert", "spectrum", "spin"]],
    ]:
        print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name)
    flags = [nine.CXX, "-O3", "-std=c++20", "-I", nine.FRONT]
    nine.call([*flags, "-c", nine.FRONT / "field.cpp", "-o", "field.o"])
    for s in ("base", "rank", "ident", "drop", "end", "products"):
        nine.call([*flags, s + ".cpp", "field.o", "-lz", *nine.BLAS, "-o", s])


def shape(s):
    return tuple(ord(x) - 64 for x in s)


def bounds():
    tab = {tuple(r["t"]): r for r in json.load(gzip.open(TABLE))}
    sys.path.insert(0, str(Path.cwd()))
    import spectrum

    spectrum.collect()
    spectrum.first_page()
    from spin import allr, lr, e, allcounts

    t = shape("GFD")
    exp = [1822, 11137, 24444, 27771, 17963, 6460, 1147, 74]
    z = allcounts(17)
    assert [z[t, i] for i in range(8)] == [e[t].get(i, 0) for i in range(8)] == exp
    h = {s: [v[2] for v in row["checks"].get("open", [])] for s, row in tab.items()}
    h[t] = [0, 47, 0, 19, 0, 0, 0, 0]
    w = allr(h)[t]
    assert [w[p, 2 - p] for p in range(3)] == [4, 3, 0]
    assert dict(lr(shape("DBBB"), (4, 1, 1)))[shape("FECB")] == 1
    print(
        "GFD length 15 before drops",
        w[0, 2],
        w[1, 1],
        w[2, 0],
        "quartic multiplicity",
        1,
    )
    for s, y, values in (
        ("FECB", 14, (194, 193, 129)),
        ("FECB", 13, (0, 0, 7)),
        ("EDBBB", 14, (1, 1, 14)),
        ("EDBBB", 13, (1, 0, 0)),
    ):
        r = tab[shape(s)]
        actual = tuple(r[k][y] for k in ("H", "stable_image", "ideal_H"))
        assert actual == values, (s, y, actual)
    return tab


def run(p, tab):
    for src, tag in (("local", "rules"), ("loop", "loop"), ("insert", "in")):
        nine.py(src + ".py", p, log=tag + p)
    assert Path("rules" + p).read_text().splitlines()[0] == p + " 41"
    nine.call(["./ident", "rules" + p], log="check" + p)
    tests = Path("check" + p).read_text().splitlines()
    assert len(tests) == 20 and all(r.endswith("passed") for r in tests)
    print(p, "hook transgressions", len(tests))
    from spectrum import c

    seq = set(s for s in c.shapes(shape("FECB")) if sum(s) in (10, 11, 12, 13))
    names = sorted(
        {nine.label(t) for t in seq}
        | set(
            "FECB ECC EDC FCC GDC EED EDBBB FDBBA BBBBB CBBBA CCBAA CCBBB DBBAA DBBBB DCAAA DCBBA DDBAA EBAAA EBBBA ECBAA EDAAA".split()
        )
    )
    args = ["rules" + p, "b" + p]
    nine.call(["./base", *args, *names], log="base" + p, VERIFY="1")
    nine.call(["./rank", *args, "GFD"], log="large" + p, VERIFY="1")
    checked = set()
    for name in ("base", "large"):
        for line in Path(name + p).read_text().splitlines():
            if not line.startswith("e2 "):
                continue
            _, s, *v = line.split(" cpu ")[0].split()
            v = list(map(int, v))
            assert s not in checked
            checked.add(s)
            if s == "GFD":
                assert v[::3] == [1822, 11137, 24444, 27771, 17963, 6460, 1147, 74]
                assert v[2::3] == [0, 47, 0, 19, 0, 0, 0, 0]
                assert all(
                    a == v[3 * i + 1] + v[3 * i + 2] + (v[3 * i - 2] if i else 0)
                    for i, a in enumerate(v[::3])
                )
                print(p, line)
            else:
                r = tab[shape(s)]["checks"]
                assert v == sum(r.get("open", []), []) or not (
                    any(v) or r.get("open")
                ), (s, v, r)
    assert checked == set(names) | {"GFD"}
    for task in ("drop", "end", "products"):
        nine.call(["./" + task, *args], log=task + p)
        lines = Path(task + p).read_text().splitlines()
        for line in lines:
            if not line.startswith(("channel ", "in ")):
                print(p, line)
        if task == "end":
            assert lines[-1] == "pair EDBBB 17 13 1 1"
        if task == "products":
            assert lines[-1].startswith("final " + p + " rows 40 cols 196 ranks 40 42 ")
    print("passed", p, nine.usage())


if __name__ == "__main__":
    with TemporaryDirectory(suffix=".nosync") as d:
        os.chdir(d)
        stage()
        tab = bounds()
        for p in ("251", "239"):
            run(p, tab)
