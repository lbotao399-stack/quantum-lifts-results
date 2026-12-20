"""Exact component controls for the proof on the maximal positive shift."""

from pathlib import Path
from itertools import combinations, product
from collections import Counter
import sys

from flint import fmpz_mat
import colour

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "g2_current_20261220"))
import jets
import ordered


def verify_pairs():
    # Test all choices of remaining flavours. The five-leg tensors in
    # jets.py here use only colours 0,...,7 of its matrix subalgebra.
    tests = colour.tests[3][0]
    ordered.calibration()
    count = columns = rank = 0
    for dots in range(2, 8):
        for bits in product(range(2), repeat=3):
            if dots + sum(bits) < 3:
                continue
            for j in range(dots + 1):
                n = (dots - j, j, *bits)
                t = (n[0], n[1], sum(a << i for i, a in enumerate(bits)))
                a = jets.check(t, tests)
                b = ordered.test(n)
                assert a == b and a[0] - a[1] == int(not any(bits))
                count += 1
                columns += a[0]
                rank += a[1]
    print("two inputs, independent joins and trace splits", count, columns, rank)


def select(n, dots, bits):
    # Actual unordered output pair labels in the graded algebra. No
    # ordering by flavour when testing the minimum number of dots.
    rows = {}
    for j in range(dots + 1):
        for x, y in ordered.decompose((j, dots - j, *bits), 2):
            r = min(sum(x[:2]), sum(y[:2]))
            if r < n:
                continue
            assert (x, y) not in rows
            u, v = sorted((x, y), key=lambda w: sum(w[:2]))
            h = next(
                k
                for k in ordered.split(u)
                if any(sum(z[:2]) == 1 and ordered.jet(z) == 1 for z in k[:2])
            )
            a, b, f = h
            assert abs(f) * (1 + (a == b)) == 1
            # All possible other parents of this row are earlier
            # in the filtration. This checks size-one and coincident
            # jet cases, even at the smallest allowed r.
            key = tuple(sorted((a, b, v)))
            assert max(sum(w[:2]) for w in key) == sum(v[:2])
            assert min(sum(w[:2]) for w in (a, b)) == 1
            for w in (a, b):
                assert sum(w[:2]) < r
            rows[x, y] = (r, key, a == b)
    assert len(rows) == len({q[1] for q in rows.values()})
    return rows


def verify_brackets():
    for size in (3, 5):
        b = colour.bases(size)
        d = len(b)
        for same in (False, True):
            # Dualize the isolated single-letter split. If both odd
            # letters are equal labels, antisymmetrize their colours.
            choices = list(combinations(b, 2) if same else product(b, b))
            block = fmpz_mat(
                [[colour.h(colour.L(x, y), z) for z in b] for x, y in choices]
            )
            assert block.rank() == d
            print(
                "algebra dimension",
                d,
                "identical labels",
                same,
                "rows",
                block.nrows(),
                "rank",
                block.rank(),
            )


def verify_many():
    for n in (2, 3, 4, 5):
        a = Counter()
        for m, bits in product(range(2 * n, 2 * n + 6), product(range(2), repeat=3)):
            for (x, y), (r, key, same) in select(n, m, bits).items():
                a["pairs"] += 1
                a["repeated split"] += int(same)
                a["equal outputs"] += int(x == y)
                for d in (8, 10):
                    a[d] += (
                        d * d if x != y else d * (d + (-1) ** ordered.parity(x)) // 2
                    )
        print(
            "shift",
            n,
            "pair labels",
            a["pairs"],
            "repeated split",
            a["repeated split"],
            "equal outputs",
            a["equal outputs"],
            "colour dimensions",
            a[8],
            a[10],
        )
        assert a["equal outputs"] > 0
        assert bool(a["repeated split"]) == (n == 2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for size in (3, 5):
        colour.check(size)
    verify_pairs()
    verify_brackets()
    verify_many()
