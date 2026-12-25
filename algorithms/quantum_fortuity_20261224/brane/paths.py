"""Recompute the signs from edge differences and the colours from two trace sums."""

from functools import cache
from itertools import permutations, product
from math import prod

from dual import DUAL, G, bracket, colour, inner, sign, unit
from cartesian import MASKS, PHASES  # noqa: E402
from detector import incidence  # noqa: E402


@cache
def vertex(z, u, v):
    return inner(z, bracket(u, v))


def check():
    for i, j in product(range(8), repeat=2):
        assert inner(G[i], DUAL[j]) == int(i == j)
    # Convert the second endpoint to the same b=-x123 convention as the inputs.
    counts = 0
    for triple in product(range(7), repeat=3):
        if tuple(sorted(triple)) != triple:
            continue
        for h, phase in [(2, 1), (6, 1), (7, -1)]:
            selected = incidence(tuple(MASKS[i] for i in triple)).get((0, h), 0)
            if not selected:
                continue
            assert triple in [(1, 3, 3), (3, 4, 6), (3, 3, 4), (3, 3, 3)]
            for p in permutations(triple):
                s = (
                    sign(tuple(i for i in p if i >= 4))
                    * prod(PHASES[i] for i in p)
                    * phase
                )
                coeff = incidence(tuple(MASKS[i] for i in p))
                assert s * coeff[0, h] == 1
                # Opposite orientation, ordered exterior outputs, skew cubic matrix.
                assert -s * coeff[h, 0] * (-1) ** (3 + h.bit_count()) == 1
                counts += 1
    assert counts == 24
    print("Signed endpoint checks in both orders", counts)
    # Each internal edge uses all nine matrix units. The centre is killed by a bracket.
    edges = [(unit(i, j), unit(j, i)) for i, j in product(range(3), repeat=2)]
    left = {}
    right = {}
    for x, i in product(range(8), repeat=2):
        left[x, i] = [(u, v) for t, u in edges if (v := vertex(DUAL[x], t, G[i]))]
        right[x, i] = [(t, v) for t, u in edges if (v := vertex(DUAL[x], u, G[i]))]
    checks = 0
    for d, e in product(range(8), repeat=2):
        for xyz in product(range(8), repeat=3):
            if tuple(sorted(xyz)) != xyz:
                continue
            val = sum(
                a * b * vertex(DUAL[y], u, v)
                for x, y, z in permutations(xyz)
                for u, a in left[x, d]
                for v, b in right[z, e]
            )
            assert val == colour(d, e, xyz) == -colour(e, d, xyz)
            checks += 1
    print("Cubic colour tests including both orientations", checks)
