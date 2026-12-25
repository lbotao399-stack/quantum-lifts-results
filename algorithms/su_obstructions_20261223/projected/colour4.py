"""Reconstruct the signed SU(4) table and the independent Weyl group tests."""

import os
import shutil
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ALG = HERE.parents[1]
U30 = ALG / "su4_window_20261221/level30"
sys.path.insert(0, str(U30))
import replay as r  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def table(destination, later=False):
    destination = destination.resolve()
    with TemporaryDirectory() as temp:
        r.old.stage(Path(temp))
        os.environ["FRONT"] = str(r.BASE)
        import tables

        original = tables.setup

        def setup(*args):
            original(*args)
            roots = "CBBBBB DDDBB EEEB FDBBB FFF GECB HBBBB HFD ICCB JDD".split()
            if later:
                roots = ["FFF", "CCCBBB", "BBBBBBB"]
            shapes = [tuple(ord(i) - 64 for i in name) for name in roots]
            diagrams = sorted(
                set().union(*(tables.c.shapes(t) for t in shapes)),
                key=lambda t: (sum(t), t),
            )
            assert len(diagrams) == (146 if later else 364)
            tables.c.diagrams = lambda _: diagrams

        tables.setup = setup
        try:
            tables.build("SU4", 36, 251, 1, destination)
        finally:
            tables.setup = original
        chars = tables.c
        for t, y, count in (
            ((6, 6, 6), 12, 80670),
            ((6, 6, 6), 13, 109428),
            ((6, 6, 6), 14, 97902),
            ((5, 5, 5, 2), 12, 700509),
            ((5, 5, 5, 2), 13, 585337),
            ((4, 4, 4, 2, 2), 11, 792081),
            ((4, 4, 4, 2, 2), 12, 622050),
        ):
            assert chars.cochains(4, t)[y][0] == count
    r.digest(destination)


def diagonal(w):
    src = (r.THREE / "weyl.py").read_text().split("    from compare import")[0]
    src = src.replace("Path(__file__).resolve().parent.parent", "Path(sys.argv[2])")
    src += "    make([(6,6,6),(4,4,4,2,2),(5,5,5,2),(2,)*7],int(sys.argv[1]))\n"
    (w / "weights.py").write_text(src)
    shutil.copyfile(r.THREE / "diagonal.cpp", w / "cart.cpp")
    r.apply(w, U30 / "cart.patch")
    r.build(w, "cart", ["cart.cpp", r.BASE / "prefix.cpp", *r.sources()])
    for p in (251, 239):
        with TemporaryDirectory(dir=w) as sub:
            d = Path(sub)
            data, log = d / "diagonal", d / "output"
            r.call(d, [*r.PY, w / "weights.py", p, ALG], data)
            r.digest(data)
            r.call(d, [w / "cart", data], log)
            rows = {}
            for line in log.read_text().splitlines():
                t, y, h, m = line.split()
                assert (t, int(y)) not in rows
                rows[t, int(y)] = (int(h), int(m))
            for tag, y, h, m in (
                ("EDDB", 12, 52, 50),
                ("EEEA", 12, 54, 50),
                ("EEDA", 12, 57, 54),
                ("EDCB", 12, 12, 12),
                ("EDDA", 12, 11, 11),
                ("EEE", 12, 4, 4),
                ("FFF", 12, 22, 15),
                ("FFF", 14, 14, 14),
                ("EEEB", 12, 334, 218),
                ("DDDBB", 12, 130, 92),
                ("BBBBBBB", 10, 1, 1),
            ):
                assert rows[tag, y] == (h, m)
                print(p, tag, y, h, m, flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 3:
        assert sys.argv[1] == "--later"
        table(Path(sys.argv[2]), True)
    elif len(sys.argv) == 2:
        table(Path(sys.argv[1]))
    else:
        with TemporaryDirectory() as sub:
            diagonal(Path(sub))
