"""Threshold products, census inputs and counts for the earlier family."""

import csv
from collections import Counter
from itertools import product
from math import comb
from pathlib import Path
import sys
import gzip
from flint import fmpz_mat

from source import CENSUS

BASE = Path(__file__).resolve().parents[1]
for name in (
    "su3_lower_20261224",
    "su3_collision_20261224",
    "collision_multiplets_20261224",
):
    sys.path.insert(0, str(BASE / name))

from counts import odd_basis, series  # noqa: E402
from walls import missing, words  # noqa: E402
from flavour import fixed, polar, triples, diff  # noqa: E402


def seeds():
    tests = {
        (30, 0, 0, 7, 4, 4, 10, -1): 1,
        (32, 0, 0, 8, 4, 4, 11, 1): 1,
        (30, 1, 1, 6, 3, 3, 10, -1): 0,
        (32, 1, 1, 7, 3, 3, 11, 1): 0,
        (32, 0, 0, 8, 4, 4, 10, 1): 64,
    }
    with gzip.open(CENSUS / "su3-36.csv.gz", "rt") as f:
        for row in csv.reader(f):
            if not row[0].isnumeric():
                continue
            key = tuple(map(int, row[:8]))
            if key in tests:
                co, inc, out, dim = map(int, row[8:12])
                assert co - inc - out == dim == tests.pop(key)
    assert not tests
    print(
        "Seed source and first-target dimensions: 1,0 and 1,0. Preceding Cartan check: 64."
    )


def count():
    ranks = [missing(w, 22) for w in words(0, 2)]
    assert (len(ranks), sum(x[1] for x in ranks), sum(x[0] for x in ranks)) == (
        12,
        691,
        1,
    )
    assert [x for x in ranks if x[0]] == [(1, 11, 11)]
    print("Before source: 12 lists, 691 unmatched rows, at most one missing.")
    rows = list(odd_basis(10))
    assert len(rows) == len(set(rows)) == 125
    assert Counter((m, sum(w)) for m, w, t, s in rows) == {
        (m, r): n for (h, m, r), n in series().items() if h == 3
    }
    assert sum(m > 0 and sum(w) < 2 for m, w, t, s in rows) == 34
    assert [x for x in rows if x[0] > 0 and sum(x[1]) >= 2] == [
        (1, (2, 0, 0), (0, 0, 0), (10, 0, 0, 0, 0, 0, 0))
    ]
    spare = Counter()
    for m, w, tr, (p, x, y, h, i, j, f) in rows:
        if m:
            continue
        # Cost of the leading products in t alone. The other two
        # undifferentiated central scalars are part of the seed polynomial.
        cost = i + j + 2 * h + 2 * f + w[0] + 2 * (w[1] + w[2])
        spare[p - cost] += 1
        assert p - cost >= 3
        assert (p - cost in (3, 4)) or any(
            3 + 2 * a + 3 * b == p - cost for a, b in product(range(4), repeat=2)
        )
    assert spare == {3: 7, 4: 23, 5: 24, 6: 19, 7: 17}
    print("Threshold products by spare first-scalar power:", sorted(spare.items()))
    print("Opposite sign to length: 125 -> 91 -> 90.")


def check_factors():
    # Coordinates (w_1,F) in the graded threshold module.
    for t in range(1, 6):
        data = fmpz_mat([[1, 6 * t], [2 * t, -6 * t * t]])
        combine = fmpz_mat([[t, 1], [2 * t, -1]])
        assert combine * data == fmpz_mat([[3 * t, 0], [0, 18 * t * t]])
    assert 8 * 122880 * 4 * 2 * 3 * 4 * 3 * 7 == 1981808640
    assert 81 * 1981808640 == 160526499840
    for m in range(1, 41):
        b = 6 + 2 * m
        k = 2 * b - 6
        assert 40 + 12 * m + 2 * k == 72 + 20 * (m - 1)
        assert b + 2 + k == 3 * b - 4 and b + 5 + k == 3 * b - 1
        assert (5 * b + 8) // 2 - 1 <= 3 * b - 1
        assert (b - 2) + (k + 4 - 6) == 3 * (b - 2) - 4
        assert 40 + 12 * m + 2 * (k + 4) == 80 + 20 * (m - 1)
    print("Threshold factors, two detector values and charges passed.")


def flavour():
    size, counts = polar(10)
    assert size == 546
    w = (5, 5, 4)
    s = list(triples(2))
    a = fmpz_mat(
        [
            [
                comb(i[0], x[0]) * comb(i[1], x[1]) * comb(i[2], x[2])
                for z in s
                for i in [diff(w, z)]
            ]
            for x in s
        ]
    )
    assert a.det() == 7986 and dict(counts)[6, 7986] == 45
    print("Level 76 at (13,13,12):", a, "determinant", a.det(), sep="\n")
    fixed(3, 10, 1, 4)


def run():
    seeds()
    count()
    check_factors()
    flavour()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    run()
