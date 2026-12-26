"""Signed incident ranks at (9,5,5) of length 12, including every flavour summand."""

import sys
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE / "su_obstructions_20261223/transfer"))
from verify import run, build, shape, tables  # noqa: E402
from primaries.verify import code  # noqa: E402


def weights():
    # Top length at most 12 since each letter carries any flavour at most once.
    for i in range(9, 13):
        for j in range(min(i, 19 - i), 0, -1):
            k = 19 - i - j
            if not 0 <= k <= min(5, j):
                continue
            t = tuple(a for a in (i, j, k) if a)
            m = sum(k <= 14 - q <= j and 14 - q <= 9 <= q for q in range(j, i + 1))
            if m:
                yield code(t), m


def compare(at, prime):
    at.mkdir()
    base = tables.setup
    t = dict(weights())
    assert len(t) == 19

    def setup(*a):
        base(*a)
        diag = sorted(
            set().union(*(tables.c.shapes(shape(tag)) for tag in t)),
            key=lambda w: (sum(w), w),
        )
        assert len(diag) == 255
        tables.c.diagrams = lambda _: diag

    tables.setup = setup
    try:
        with redirect_stdout(sys.stderr):
            tables.build("SU3", 38, prime, 1, at / "table")
    finally:
        tables.setup = base
    print(prime, sha256((at / "table").read_bytes()).hexdigest())
    (at / "frames").mkdir()
    ranks = {}
    for tag, m in t.items():
        with redirect_stdout(sys.stderr):
            text = run(
                at,
                [at.parent / "kernel", "table", tag],
                tag + ".split",
                LAST_Y=12,
                SU_RUNS=at / "frames",
                THRESH=515,
                FRAME_MIB=110,
                CHUNK=960,
                STREAM=9000,
                KEEP=300,
                SLAB=233,
                SIGN_ONLY=0,
            )
        (row,) = [x for x in text.splitlines() if x.startswith("row ")]
        v = list(map(int, row.split(" elapsed")[0].split()[3:]))
        assert len(v) == 26 and min(v) >= 0
        counts = tables.c.cochains(3, shape(tag))
        for h in range(13):
            assert counts[h][0] == (v[2 * h - 2] if h else 0) + v[2 * h] + v[2 * h + 1]
        inc, _, out, h = v[-4:]
        ranks[tag] = m, inc, out, h
    return ranks


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    with TemporaryDirectory() as work:
        d = Path(work).resolve()
        with redirect_stdout(sys.stderr):
            build(d, ("kernel",))
        first = compare(d / "251", 251)
        assert first == compare(d / "239", 239)
    print("Shape, multiplicity, incoming, outgoing, upper")
    for tag, vals in first.items():
        print(tag, *vals)
    totals = tuple(sum(v[0] * v[j] for v in first.values()) for j in range(1, 4))
    assert totals == (38691, 118241, 188)
    print("Full cochains, ranks, upper", sum(totals), *totals)
