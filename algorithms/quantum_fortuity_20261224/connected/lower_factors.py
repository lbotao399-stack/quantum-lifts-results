"""Test specific bases, derivative parents and all possible lower leading terms."""

from functools import cache

from columns import (
    bilinears,
    col,
    first12,
    level11,
    level14,
    quartics,
    right,
    second12,
    stress,
)
from contour import D, K, U, V, words
from factor_spaces import dimensions, rows
from low import inputs, project, relations

from fermat import tree
from leigh import derivative, multiply
from partners18 import flavour_sum
from products18 import closed, phases
from short_pairs import curl, gain
from singlets import rotate
from traces18 import echelon, integral


@cache
def denom(d, p, m, y, c, h, finite):
    den = relations(d, p, m, y, c, h).copy() if finite else []
    den.extend(
        integral(project(tree(k, 4), c, h)) for k in inputs(d, p, m, y - 1, c, h)
    )
    if m:
        den.extend(
            integral(project(rotate({k: 1}, False), c, h))
            for k in inputs(d, p + 1, m - 1, y, c, h)
        )
    return echelon(den)


@cache
def solutions(d, p, m, y, c, h, finite, cap):
    return [
        integral(project(x, c, h))
        for f in phases(d)
        if f[1] == f[2]
        for x in closed(d, p, m, y, f, finite, cap)
    ]


def space(d, p, m, y, c, h, finite, cap):
    return gain(
        denom(d, p, m, y, c, h, finite), solutions(d, p, m, y, c, h, finite, cap)
    )


def ceilings():
    expected = [
        ((14, 2, 0, -1, 1), [[6, 6, 5, 11, 11, 10], [1, 1, 1, 3, 2, 2], [0] * 6]),
        ((11, 1, 1, -1, 1), [[0, 0, 0, 2, 1, 1], [0] * 6]),
        ((13, 2, 1, 1, 1), [[4, 2, 2, 8, 2, 2], [0] * 6]),
        ((10, 1, 0, 1, 1), [[1, 0, 0, 5, 0, 0], [0] * 6]),
        ((12, 2, 0, 1, -1), [[1, 1, 1, 3, 2, 2], [0] * 6, [0] * 6]),
    ]
    for (j, t, spin, c, h), ref in expected:
        found = []
        for d, p, m, y, a in rows(j, spin):
            if a != t:
                continue
            z = []
            for f in (False, True):
                b = [space(d, p, m, y, c, h, f, k) for k in range(3)]
                assert b[0] == dimensions(d, p, m, y, c, h, f, False) - dimensions(
                    d, p + 1, m - 1, y, c, h, f, False
                )
                z.extend(b)
            found.append(z)
        assert found == ref
        print("Lower constraints", j, t, spin, c, h, found)


def test(row, stable, extra=(), cap=2):
    c, h = row[-2:]
    for finite, v in ((False, stable), (True, list(stable) + list(extra))):
        cols = [integral(project(x, c, h)) for x in v]
        den = denom(*row, finite)
        z = solutions(*row, finite, cap)
        assert gain(den, cols) == len(cols) == gain(den, z + cols) == gain(den, z)


def bases():
    a, b, dot = level14()
    test((7, 0, 0, 5, -1, 1), a, b)
    test((4, 1, 1, 4, -1, 1), dot[:1], dot[1:])
    test((4, 1, 0, 4, -1, 1), [], [level11()])
    test((6, 0, 0, 4, 1, -1), [first12], [second12])
    test((5, 1, 0, 4, 1, 1), [multiply(j, stress) for j in bilinears])
    test((5, 0, 0, 4, 1, -1), [K], [V, D])
    test((5, 0, 0, 3, -1, 1), [U])
    test((4, 0, 0, 4, 1, 1), quartics[:8])
    test((1, 1, 1, 3, 1, 1), quartics[8:])
    test((3, 1, 0, 2, 1, 1), [stress])
    test((2, 1, 0, 2, 1, 1), [derivative(v, 1) for v in bilinears])
    print(
        "Complete bases at fourteen, eleven, twelve, thirteen, ten, eight, nine and seven verified"
    )
    # The entries below are tested on the tree page, before discarding
    # the translated partners. At j=12 use the alternating part only.
    for row, cols, expected in [
        ((3, 1, 0, 4, -1, 1), right, 3),
        ((3, 1, 0, 3, 1, 1), [derivative(col("XYZ", "XZY"), 1)], 1),
        ((0, 2, 1, 2, 1, 1), [derivative(col("L-L+"), 1)], 1),
        ((2, 1, 1, 3, -1, 1), [curl(col("YZL+", "ZYL+"))], 1),
        ((3, 1, 1, 4, 1, -1), [curl(flavour_sum(words((1, "XYZL+")), -1))], 1),
    ]:
        for finite in (False, True):
            q = [project(x, *row[-2:]) for x in cols]
            assert gain(denom(*row, finite), q) == expected, (
                row,
                finite,
                expected,
                gain(denom(*row, finite), q),
            )
            assert gain(denom(*row, finite), solutions(*row, finite, 0) + q) == space(
                *row, finite, 0
            )
    print(
        "Three cyclic doublets and the four competing translations checked at both ranks"
    )


def run():
    ceilings()
    bases()
