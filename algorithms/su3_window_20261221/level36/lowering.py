"""Signed lower bounds from stable kernels and quotients at level 36."""

from collections import Counter, defaultdict
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from window import code, level, shape, vertical
from level34.census import previous, signed_dim

# Lines in the kernel of diagonal restriction on the stable image.
KERNEL = {"DDD": 9, "EEE": 10, "FEE": 11, "EEDB": 11, "FDDAA": 11}
# Lines in cohomology modulo the stable image. At HED only one of
# the two copies is a new lowest vector.
EXTRA = {
    "BBBBB": 7,
    "CCBBBB": 9,
    "DBBBBAA": 9,
    "DCCBB": 9,
    "EDDB": 10,
    "GDD": 10,
    "FDDB": 11,
    "GDDA": 11,
    "HDD": 11,
    "HED": 11,
    "IDD": 12,
}


def kernels(t, y):
    return [s for s, k in KERNEL.items() if y == k and vertical(shape(s), t)]


def lifts(t, y, b):
    if b != int(y != 11):
        return []
    return [s for s, k in EXTRA.items() if y == k and vertical(shape(s), t)]


def verify(rows, new, cartan):
    assert all(level(u) == 36 for u in new)
    for s, y in KERNEL.items():
        t = shape(s)
        assert t not in new
        assert rows[t]["stable"][y] - cartan[t, y] == 1
        assert all(rows[u]["stable"][y] == cartan[u, y] for u in previous(t))
    for s, y in EXTRA.items():
        t = shape(s)
        b = int(y != 11)
        assert t not in new

        def quotient(u):
            return signed_dim(rows[u], y, b) - (
                rows[u]["stable"][y] if y % 2 == b else 0
            )

        assert quotient(t) == 1 + int(s == "HED")
        if y in (9, 12):
            assert signed_dim(rows[t], y, b) == rows[t]["proper_by_sign"][y][b]
        nz = {code(u): quotient(u) for u in previous(t) if quotient(u)}
        assert nz == ({"HDD": 1} if s == "HED" else {}), (s, y, nz)
    assert vertical(shape("HDD"), shape("HED"))
    opposite = Counter()
    surplus = defaultdict(list)
    for t in sorted(new):
        r = rows[t]
        for b in (0, 1):
            slack = []
            for y in range(sum(t) + 1):
                h = signed_dim(r, y, b)
                ordinary = y % 2 == b
                lower = cartan[t, y] + len(kernels(t, y)) if ordinary else 0
                lower += len(lifts(t, y, b))
                assert 0 <= lower <= h, (t, y, b, lower, h)
                if h > lower:
                    surplus[y].append((code(t), (-1) ** b, h - lower))
                slack.append(h - lower)
                if not ordinary and h:
                    opposite[code(t), y, (-1) ** b] = h
                    print(
                        "opposite",
                        code(t),
                        y,
                        (-1) ** b,
                        r["C"][y][b],
                        r["rank_by_sign"][y - 1][b],
                        r["rank_by_sign"][y][b],
                        h,
                    )
            assert not any(a and z for a, z in zip(slack, slack[1:])), (t, b, slack)
            assert sum((-1) ** y * n[b] for y, n in enumerate(r["C"])) == sum(
                (-1) ** y * signed_dim(r, y, b) for y in range(sum(t) + 1)
            )
    print("Opposite positions and copies", len(opposite), sum(opposite.values()))
    for y in sorted(surplus):
        print("Excess over lower bounds", y, sorted(surplus[y]))
    return opposite
