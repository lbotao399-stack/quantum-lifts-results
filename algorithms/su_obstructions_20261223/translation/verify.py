"""The first-row translation quotient at HBBBB in four colours."""

import argparse
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[1]
U30 = ALG / "su4_window_20261221/level30"
sys.path.insert(0, str(U30))
import replay as r  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")

r.ENV.update(
    FRONT=str(r.BASE),
    CACHE_MIB="8200",
    STREAM="11700",
    CHUNK="1344",
    KEEP="685",
    SIGN_ONLY="0",
)
r.ENV.pop("ALLROWS", None)

CASES = {
    "FBBBB": (12, 9860, 2792, 1),
    "GBBBB": (12, 37381, 19732, 63),
    "HBBBB": (12, 76053, 67173, 332),
    "IDD": (13, 44487, 50149, 0),
}


def cartan(w):
    # With p=239 the input matrices and column ordering both change.
    src = (r.THREE / "weyl.py").read_text().split("    from compare import")[0]
    src = src.replace("Path(__file__).resolve().parent.parent", "Path(sys.argv[2])")
    src += "    make([(8,2,2,2,2)],int(sys.argv[1]))\n"
    (w / "weights.py").write_text(src)
    shutil.copyfile(r.THREE / "diagonal.cpp", w / "cart.cpp")
    r.apply(w, U30 / "cart.patch")
    mark = "      if (M.n)\n        basis"
    r.edit(w / "cart.cpp", mark, (HERE / "quotient.inc").read_text() + mark)
    r.build(w, "cart", ["cart.cpp", r.BASE / "prefix.cpp", *r.sources()])
    r.digest(w / "cart.cpp")
    rows = []
    for p in (251, 239):
        with TemporaryDirectory(dir=w) as sub:
            d = Path(sub)
            table, log = d / "diagonal", d / "output"
            r.call(d, [*r.PY, w / "weights.py", p, ALG], table)
            r.digest(table)
            r.call(d, [w / "cart", table], log)
            data = {}
            for line in log.read_text().splitlines():
                fields = line.split()
                if fields[0] == "append":
                    data[fields[1]] = list(map(int, fields[2:]))
                    print(p, line)
                elif fields[:2] == ["FBBBB", "12"]:
                    assert fields[2:] == ["1", "1"]
            assert data == {
                "GBBBB": [1, 122, 62, 1, 1, 62],
                "HBBBB": [122, 975, 331, 121, 61, 391],
            }
            assert data["HBBBB"][3] == data["GBBBB"][1] - data["GBBBB"][3]
            rows.append(data)
    assert rows[0] == rows[1]
    return data["HBBBB"][-1] - data["HBBBB"][3]


def stage(w):
    r.old.stage(w)
    shutil.copyfile(r.BASE / "prefix.cpp", w / "bounded.cpp")
    r.apply(w, U30 / "bounded.patch")
    for f in (
        r.SU3 / "level34/endpoints.cpp",
        r.SU3 / "level34/bounds.cpp",
        r.BASE / "field.cpp",
        r.SU3 / "solve.cpp",
    ):
        shutil.copyfile(f, w / f.name)
    r.apply(w, r.SU3 / "level35/panels.patch")
    (w / "field.cpp").rename(w / "signed.cpp")
    r.apply(w, r.SU3 / "level36/reduce.patch")
    r.edit(w / "bounds.cpp", "fold && unitary == 3", "fold && unitary == 4")
    r.edit(w / "bounds.cpp", "frame_cap = 96ull", "frame_cap = 505ull")
    for n in ("tables.py", "bounded.cpp", "bounds.cpp", "endpoints.cpp", "signed.cpp"):
        r.digest(w / n)
    r.call(
        w,
        [
            r.old.CXX,
            "-O3",
            "-std=c++17",
            "-I",
            r.SU3 / "level35",
            "-I",
            r.SU3 / "level34",
            "-I",
            r.BASE,
            "bounds.cpp",
            "endpoints.cpp",
            "bounded.cpp",
            r.BASE / "slots.cpp",
            *r.old.LIB,
            "-o",
            "signed",
        ],
    )


def table(w, p):
    os.environ["FRONT"] = str(r.BASE)
    import tables

    original = tables.setup

    def setup(*args):
        original(*args)
        shapes = [tuple(ord(i) - 64 for i in name) for name in CASES]
        diagrams = sorted(
            set().union(*(tables.c.shapes(t) for t in shapes)),
            key=lambda t: (sum(t), t),
        )
        tables.c.diagrams = lambda _: diagrams

    tables.setup = setup
    try:
        tables.build("SU4", 36, p, 1, w / "table")
    finally:
        tables.setup = original
    r.digest(w / "table")
    return tables.c


def signed(w, p):
    stage(w)
    c = table(w, p)
    for tag, (y, inc, out, upper) in CASES.items():
        t = tuple(ord(i) - 64 for i in tag)
        dims = [v[0] for v in c.cochains(4, t)]
        r.ENV["LAST_Y"] = str(14 if tag == "GBBBB" else y)
        with TemporaryDirectory(dir=w) as sub:
            path = Path(sub) / tag
            r.call(sub, [w / "signed", w / "table", tag], path)
            (line,) = [
                z.split(" elapsed")[0]
                for z in path.read_text().splitlines()
                if z.startswith("row ")
            ]
        prefix, label, sign, *fields = line.split()
        assert (prefix, label, sign) == ("row", tag, "0")
        ranks = list(map(int, fields[::2]))
        diff = list(map(int, fields[1::2]))
        assert len(ranks) == len(diff) == (16 if tag == "GBBBB" else y + 1)
        assert min(ranks + diff) >= 0
        for i, v in enumerate(ranks):
            assert dims[i] == v + (ranks[i - 1] if i else 0) + diff[i]
        assert (ranks[y - 1], ranks[y], diff[y]) == (inc, out, upper)
        print(p, tag, y, dims[y], inc, out, upper)
        if tag == "GBBBB":
            assert c.top(4, t) == 0
            assert diff[::2] == [0, 0, 0, 0, 67, 251, 63, 0]
            assert diff[1::2] == [0] * 8
            euler = sum(dims[::2]) - sum(dims[1::2])
            assert sum(diff[::2]) == euler == 381
            print(line)
            print("Euler", euler, "remaining", euler - 67 - 251)


def run():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cartan-only", action="store_true")
    parser.add_argument("--prime", type=int, choices=(251, 239), default=251)
    args = parser.parse_args()
    with TemporaryDirectory(suffix=".nosync") as tmp:
        w = Path(tmp).resolve()
        n = cartan(w)
        assert n == 270
        if not args.cartan_only:
            signed(w, args.prime)
            assert CASES["HBBBB"][-1] - (CASES["GBBBB"][-1] - CASES["FBBBB"][-1]) == n
            print("quotient dimension", n)


if __name__ == "__main__":
    run()
