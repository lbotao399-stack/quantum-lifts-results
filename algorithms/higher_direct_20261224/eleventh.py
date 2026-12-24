"""First order eleven. The complete earlier grades and the paired cubic upper."""

from fractions import Fraction as F
from functools import cache
from itertools import permutations
from math import factorial, prod

import sympy as sy

from planes import weights
from seventh import verify_minor, coefficients, entries
from cartan_rank import report
from ninth_checks import pairings, cycles
from projection import weights as angular
import poles


@cache
def gaussian(s, lengths):
    """Angular operator on traces of Gram powers, with remaining Gaussian."""
    k = 3 * s // 2 - sum(lengths)
    assert s % 2 == 0 and k >= 0
    return F((-1) ** k, factorial(k)) * sum(
        w * sum(p) ** k * prod(sum(y**i for y in p) for i in lengths)
        for p, w in angular(s)
    )


def polarize(s, typ):
    # Through defect five there is at most one pair of single gauginos.
    # Their alternating pairing cancels the exterior sign.
    assert sum(g == 1 for n, g in typ) <= 2
    order = tuple(i for i, (n, g) in enumerate(typ) for _ in range(n))
    group = [p for p in permutations(range(len(typ))) if tuple(typ[i] for i in p) == typ]
    orbits = {}
    for z in pairings(tuple(range(len(order)))):
        key = min(
            tuple(sorted(tuple(sorted((p[order[i]], p[order[j]]))) for i, j in z))
            for p in group
        )
        orbits.setdefault(key, []).append(z)
    matrix = sy.Matrix(
        [
            [sum(gaussian(s, cycles(a[0], z)) for z in b) for b in orbits.values()]
            for a in orbits.values()
        ]
    )
    return matrix.to_DM().rank()


def earlier():
    for d in (3, 4):
        for j, total, ordered in ((10, 85, 85), (9, 13, 0), (8, 2, 2)):
            row = report(34 + d, 17 + d, j)
            assert (row["upper"], row["lower"]) == (total, ordered)
            assert all(not t["poles"] for t in row["defects"])
            print("d", d, "grade", j, "bound", [t["upper"] for t in row["defects"]])
    ranks = []
    for e in range(4):
        part = []
        for t in poles.types(e, 8):
            assert sum(n for n, g in t) <= 6
            b = sum(g for n, g in t) // 2
            assert b <= e and (2 * (3 - e) + 8 - b) * (9 - b) > 0
            rank = polarize(8, t)
            assert rank == sum(poles.singlet(t).values())
            part.append(rank)
        ranks.append(part)
    assert list(map(sum, ranks)) == [1, 1, 3, 8]
    print("grade eight polarizations", ranks)


def residual():
    rows = [(j, w, 0) for j in (8, 9) for w in (0, 1)]
    cols = [(s, i, 0) for s in (8, 6) for i in (0, 1)]
    # Cubic polynomials in d at most, including both products below.
    for d in range(3, 7):
        M = sy.Matrix([entries(15, d, z, cols) for z in rows]).T
        assert M[:2, :2] == sy.eye(2)
        assert M[:2, 2:] == sy.Matrix([[d + 11, -1], [0, d + 8]])
        Z = M[2:, 2:] - M[2:, :2] * M[:2, 2:]
        assert Z == sy.Matrix(
            [
                [-F((d + 9) * (d**2 + 15 * d + 53), 3), d**2 + 13 * d + 41],
                [0, -F((d + 4) * (d**2 + 11 * d + 27), 3)],
            ]
        )
        if d == 3:
            print("four remaining rows", M.tolist(), "pivots", Z.diagonal().tolist())


def example():
    verify_minor(15, 11, 27, 642292205486080)
    n, p, raw = coefficients(15, 3, 11)
    assert n == 37 and p == 20 and any(j == 11 for j, t in raw)
    assert weights(n, p, 11, 0, 0) == (
        120,
        (11, 11, 11, 9, 9, 50),
        (0, 0, 0, 20, 20, 40),
    )
    assert n + 2 - 2 * (p - 11) == 21
    assert weights(n, p, 11, 1, 11) == (
        212,
        (35, 22, 22, 9, 9, 74),
        (24, 11, 11, 20, 20, 64),
    )
    print("SO", n + 2, *weights(n, p, 11, 1, 11), "coefficient", 2**9)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    earlier()
    residual()
    example()
