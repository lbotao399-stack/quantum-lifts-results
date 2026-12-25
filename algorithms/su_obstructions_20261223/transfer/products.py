"""Test both positive-sign sources against products of the level-40 translate."""

import gzip
import re
import sys
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from verify import HERE, build, run, shape, tables

if not __debug__:
    raise RuntimeError("enable assertions")


def table(d):
    base = tables.setup

    def setup(*a):
        base(*a)
        rows = sorted(tables.c.shapes(shape("HHG")), key=lambda t: (sum(t), t))
        tables.c.diagrams = lambda _: rows

    tables.setup = setup
    try:
        with redirect_stdout(sys.stderr):
            tables.build("SU3", 46, 251, 1, d / "table")
    finally:
        tables.setup = base
    data = HERE.parent / "primaries/data/GGF.cycles.gz"
    (d / "GGF.cycles").write_bytes(gzip.decompress(data.read_bytes()))
    for path in ("table", "GGF.cycles"):
        print(path, sha256((d / path).read_bytes()).hexdigest())


def check(d):
    prod = run(d, ["./parents"], "products.log")
    for name, ranks, sizes, number in (
        ("HGG", (24037, 50006, 73157, 77261), (74043, 123164), 1),
        ("HHG", (21732, 56504, 100182, 128633), (78236, 156688), 2),
    ):
        assert f"saved {name}.cols" in prod
        data = (d / f"{name}.cols").read_bytes()
        assert len(data) == sizes[1] * number
        print(name, "products", sha256(data).hexdigest())
        opts = dict(
            SIGN_ONLY=0,
            THRESH=600,
            FRAME_MIB=108,
            KEEP=360,
            STREAM=10040,
            CHUNK=1472,
            SLAB=265,
        )
        cmd = ["./kernel", "table", name]
        plain = run(d, cmd, name + ".log", LAST_Y=15, **opts)
        v = {
            int(i): (int(j), int(k))
            for i, j, k in re.findall(r"^component (\d+) (\d+) (\d+) ", plain, re.M)
        }
        assert [v[i][0] for i in range(12, 16)] == list(ranks)
        assert [v[i][1] for i in range(12, 16)] == [
            3 if name == "HGG" else 1,
            0,
            number,
            0,
        ]
        print(name, "lengths 12–15", [v[i] for i in range(12, 16)])
        (d / f"piv.{name}.0.13").rename(d / f"plain.{name}.13")
        augmented = run(
            d,
            cmd,
            name + ".augmented",
            LAST_Y=13,
            AUGMENT=13,
            EXTRA=name + ".cols",
            COLUMNS=number,
            **opts,
        )
        assert (
            f"total {ranks[0]} + rank {ranks[1] + number} + free 0 = {sizes[0]} + {number}"
            in augmented
        )
        assert ranks[1] + ranks[2] + number == sizes[1]
        print(
            next(line for line in augmented.splitlines() if line.startswith("total "))
        )
    print("All three positive copies are products or their translates.")


if __name__ == "__main__":
    with TemporaryDirectory() as root:
        d = Path(root).resolve()
        table(d)
        check(build(d, ("parents", "kernel")))
