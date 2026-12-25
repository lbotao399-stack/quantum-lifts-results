"""All possible outgoing pages on the positive-sign SU(3) triplet at level 38."""

from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from primaries.verify import (  # noqa: E402
    BASE,
    PY,
    build36,
    c,
    call,
    historical,
    level,
    sha,
    shape,
    tables,
)

if not __debug__:
    raise RuntimeError("enable assertions")

# Order, full multiplicity diagram, target length and both adjacent rank bounds.
ROWS = [
    (1, "FEEB", 12, 157699, 150341, 21),
    (2, "EDDBB", 11, 312891, 271910, 0),
    (3, "DCCBBB", 10, 133922, 106914, 115),
    (4, "CBBBBBB", 9, 9695, 7151, 1),
]


def check_shifts():
    old = historical()
    u = old["BBBBBBB"]
    assert u["H"][9] == u["opposite"][9] == 1
    assert u["stable"][9] == old["BBBBBBA"]["H"][9] == 0
    assert level(u["t"]) == 36
    t = shape("GFF")
    for r, name, y, *_ in ROWS:
        assert y == 13 - r
        assert all(x >= r + 2 for x in t)
        assert tuple(x - r for x in t) + (2,) * r == tuple(shape(name))
        assert level(shape(name)) == 38
    assert len(ROWS) == min(t) - 2
    print("lowering at the fourth target", sum(u["t"]) - u["t"][0])


def diagonal(w):
    d = w / "cart"
    d.mkdir()
    with redirect_stdout(sys.stderr):
        call(d, [*PY, BASE / "cartan.py", "table", *[r[1] for r in ROWS]])
        call(d, [w / "cartan", "table"], "log")
    cart = {}
    for line in (d / "log").read_text().splitlines():
        a = line.split()
        if a and a[0] in {r[1] for r in ROWS}:
            for item in a[1:]:
                y, rank = item.split(":")
                if int(y) % 2 == 0:
                    cart[a[0], int(y)] = int(rank.split("/")[0])
    assert [cart.get((name, y), 0) for _, name, y, *_ in ROWS] == [21, 0, 115, 0]
    print("Cartan", sha(d / "routes"))
    return cart


def table(path, p):
    # All subdiagrams, including Taylor prefixes used by the signed basis.
    base = tables.setup

    def setup(*args):
        base(*args)
        diagrams = sorted(
            set().union(*(tables.c.shapes(shape(n)) for _, n, *_ in ROWS)),
            key=lambda z: (sum(z), z),
        )
        tables.c.diagrams = lambda _: diagrams

    tables.setup = setup
    try:
        with redirect_stdout(sys.stderr):
            tables.build("SU3", 38, p, 1, path)
    finally:
        tables.setup = base


def ranks(w, p, cart):
    d = w / str(p)
    d.mkdir()
    table(d / "table", p)
    print("signed", p, sha(d / "table"))
    result = []
    for r, name, y, inc, out, bound in ROWS:
        with redirect_stdout(sys.stderr):
            call(
                d,
                [w / "signed", "table", name],
                name,
                SIGN_ONLY="0",
                LAST_Y=str(y),
                STREAM="11500",
                KEEP="580",
                CHUNK="1344",
            )
        (line,) = [
            ln.split(" elapsed")[0]
            for ln in (d / name).read_text().splitlines()
            if ln.startswith("row ")
        ]
        a = line.split()
        assert a[:3] == ["row", name, "0"]
        z = list(map(int, a[3:]))
        assert len(z) == 2 * (y + 1) and min(z) >= 0
        dim = c.cochains(3, shape(name))
        for i in range(y + 1):
            assert dim[i][0] == (z[2 * i - 2] if i else 0) + z[2 * i] + z[2 * i + 1]
            assert z[2 * i + 1] >= cart.get((name, i), 0)
        assert (z[-4], z[-2], z[-1]) == (inc, out, bound)
        print(p, r, name, y, dim[y][0], inc, out, bound, cart.get((name, y), 0))
        result.append(z)
    return result


def run():
    check_shifts()
    with TemporaryDirectory() as tmp:
        w = Path(tmp).resolve()
        with redirect_stdout(sys.stderr):
            build36.build(w)
        cart = diagonal(w)
        assert ranks(w, 251, cart) == ranks(w, 239, cart)
    print("all four signed bounds agree")


if __name__ == "__main__":
    run()
