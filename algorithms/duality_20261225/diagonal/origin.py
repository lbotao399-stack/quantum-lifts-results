"""Residue ranks for the signed three-colour source at 68 and 70."""

from collections import Counter
from itertools import product
from math import prod
from pathlib import Path
import sys

from flint import fmpz_mat

BASE = Path(__file__).resolve().parents[2]
sys.path[:0] = [
    str(BASE / sub)
    for sub in ("su3_edge_20261224", "su3_lower_20261224", "su3_collision_20261224")
]
import extension  # noqa: E402
from walls import missing, words, weights, label, pairs, rotate  # noqa: E402
from counts import odd_basis, series  # noqa: E402


def old(first):
    target = (first, 4, 4, first + 2)
    all_terms = Counter()
    block = Counter()
    for a, b, c, h, i, j, f in product(
        range(first + 1), range(5), range(5), range(2), range(2), range(2), range(5)
    ):
        w = (a + i + j + f, b + h + i + f, c + h + j + f, a + b + c + h + i + j + f)
        if any(x > y for x, y in zip(w, target, strict=True)):
            continue
        all_terms[w] += 1
        if (
            w[3] % 2
            or a + b + c < h + i + j + f
            or (a, b, c, h, i, j, f) == (1, 0, 0, 1, 0, 0, 0)
        ):
            continue
        block[w] += 1
    full = wall = image = 0
    for w, n in all_terms.items():
        m = all_terms[tuple(y - x for x, y in zip(w, target, strict=True))]
        full += n * m
        if not w[3] % 2:
            wall += n * m
        image += block[w] * m

    # Different calculation by summing the characters of each species list.
    def gen(b, c, h, k=2):
        if b == c == h == 0:
            yield ()
        for i in range(k, 8):
            dest = b - int(bool(i & 2)), c - int(bool(i & 4)), h - int(not i & 1)
            if min(dest) < 0:
                continue
            for v in gen(*dest, i):
                if i.bit_count() == 2 and v[:2] == (i, i):
                    continue
                yield (i,) + v

    traces = [0] * 3
    for w in gen(4, 4, 2):
        assert len(w) <= first + 2
        for k in range(3):
            v = 1
            for i, n in Counter(w + (1,) * (first + 2 - len(w))).items():
                if i.bit_count() == 2:
                    v *= ((1, 2, 1)[n], (1, 0, -1)[n], (1, -1, 1)[n])[k]
                else:
                    v *= (n + 1, int(n % 2 == 0), (1, -1, 0)[n % 3])[k]
            traces[k] += v
    x, y, z = traces
    assert x == full and x + y == 2 * wall
    weyl = (x + 3 * y + 2 * z) // 6
    intersection = {6: 18, 7: 41}[first]
    gap = wall - weyl - image + intersection
    assert (traces, wall, weyl, image, gap) == {
        6: ([616, -4, 1], 306, 101, 209, 14),
        7: ([798, 0, 3], 399, 134, 302, 4),
    }[first]
    print(
        "Old degree, traces, reflected, Weyl, block, intersection bound, gap",
        first,
        traces,
        wall,
        weyl,
        image,
        intersection,
        gap,
    )


def rotation(w, Y):
    c = Counter(w)
    double = [label(t) for t, r in c.items() if r == 2 and sum(t[:3]) == 2]
    species = [t for t in c if label(t) not in double]
    dims = (Y - len(w),) + tuple(c[t] for t in species)
    cols = [v for v in weights(dims) if not (sum(v) + len(double)) % 2]
    rows = []
    for y in cols:
        rest = tuple(
            sorted(
                double
                + [
                    label(t)
                    for n, t in zip(y[1:], species, strict=True)
                    for _ in range(n)
                ]
            )
        )
        if y[0] < len(rest) - 2 * pairs(rest, False):
            rows.append(y)

    def entry(x, y):
        return (1 << sum(dims)) * (x == y) + 2 * prod(
            rotate(n, i, j) for n, i, j in zip(dims, x, y, strict=True)
        )

    m = fmpz_mat([[entry(x, y) for x in cols] for y in rows])
    return len(rows) - m.rank(), len(rows)


def upper(k):
    Y = 12 + k
    tests = list(words(0, 2))
    assert all(Y - len(w) >= len(w) - 2 for w in tests)
    steps = [missing(w, Y)[:2] for w in tests]
    assert [rotation(w, Y) for w in tests] == steps
    ranked = [n for n, m in steps if n]
    count = sum(m for n, m in steps)
    assert len(tests) == 12 and count == 691
    assert ranked == {8: [1, 4, 4, 2, 3], 9: [1, 1, 1, 1]}[k]
    src = list(odd_basis(k))
    assert (
        len(set(src))
        == len(src)
        == sum(a for (h, m, r), a in series().items() if h == 3)
        == 125
    )
    print(
        "Length, lists, rows, rational deficits, block, polynomial",
        Y,
        len(tests),
        count,
        ranked,
        len(src),
        len(src) - (k == 8),
    )


def signs():
    old_top = [v for d, v in extension.slots(4, 0) if d == 11]
    assert max(d for d, v in extension.slots(4, 0)) == 11
    assert sorted(old_top) == [(0, 0, 0, 0, 4, 4, 8, 8), (0, 0, 0, 1, 3, 3, 7, 10)]
    # Basis diag(1,0,-1), diag(1,-2,1). The top cochains at m=4
    # are the tensor product of the two planes. Use both projections.
    A = fmpz_mat([[-2, 0, 0, 0], [0, -2, 0, 0], [-2, 0, 0, 0], [0, 0, -2, 0]])
    C = fmpz_mat([[1, 0, 0, 0], [0, -1, 0, 0], [0, 0, -1, 0], [0, 0, 0, 1]])
    assert A.rank() == 3
    X, n = A.nullspace()
    assert n == 1 and X == C * X
    assert (-1) * (-1) ** 5 == 1
    print("Old top lists", old_top, "kernel signs", 1, 1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    extension.census()
    extension.generators()
    signs()
    for d in (6, 7):
        old(d)
        upper(d + 2)
