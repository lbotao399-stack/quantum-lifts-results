"""Rebuild the restriction defect using only opposite nonzero weight spaces."""

from fractions import Fraction as F
from itertools import permutations, product
from exterior import add, apply, edge_product, form, inverse


def unit(i, j):
    return [(i, j, 1)]


def skew(i, j):
    return [(i, j, 1), (j, i, -1)]


def block(i, j):
    return [(i, j, 1), (4 + j, 4 + i, -1)]


def colour(family):
    if family == "SO":
        # Last two basis vectors are null with mutual pairing one.
        return skew(0, 1), skew(1, 2), skew(0, 2), [0] * 7 + [1, -1]
    if family == "Sp":
        return block(0, 1), block(1, 2), block(2, 0), [0] * 3 + [1] + [0] * 3 + [-1]
    assert family == "SU"
    return unit(0, 1), unit(1, 2), unit(2, 0), [1, 1, 1, -3]


def charged(family):
    if family == "SO":
        for i in range(7):
            yield [(i, 8, 1), (7, i, -1)], [(i, 7, 1), (8, i, -1)]
    if family == "Sp":
        for i in range(3):
            yield block(3, i), block(i, 3)
            yield unit(3, 4 + i) + unit(i, 7), unit(4 + i, 3) + unit(7, i)
        yield unit(3, 7), unit(7, 3)
    if family == "SU":
        for i in range(3):
            yield unit(i, 3), unit(3, i)


def trace(*mats):
    # Expand traces as cycles of matrix units. No bracket implementation.
    n = 0
    for p in product(*mats):
        if all(t[0] == p[i - 1][1] for i, t in enumerate(p)):
            c = 1
            for t in p:
                c *= t[2]
            n += c
    return n


def word(u, v, ordered):
    # Expansion of tr([[[u,X],Y],Z] v) by the subset acting from the left.
    n = 0
    for b in product(range(2), repeat=3):
        left = [x for x, k in zip(ordered, b) if k]
        right = [x for x, k in zip(ordered, b) if not k]
        n += (-1) ** len(left) * trace(*left[::-1], u, *right, v)
    return n


def check(family, expected):
    u, z, v, j = colour(family)
    dual = list(charged(family))
    dual += [(y, x) for x, y in dual]
    for k, (x, _) in enumerate(dual):
        for l, (_, y) in enumerate(dual):
            assert bool(trace(x, y)) == (k == l)
    values = []
    idx = sum(1 << i for i in (1, 2, 3, 5, 6, 7))
    for p in permutations(range(3)):
        result = 0
        for x, y in dual:
            weights = []
            for m in (x, y, z):
                w = {j[i] - j[k] for i, k, _ in m}
                assert len(w) == 1
                weights.append(w.pop())
            assert weights[0] == -weights[1] != 0 and weights[2] == 0
            ordered = [(x, y, z)[i] for i in p]
            # Take the t^-1 coefficient of R2 first, then apply the linear split.
            h = apply(inverse(weights, 1), edge_product(p), True)
            assert not apply(form(weights, 0), h) and not apply(form(weights, 2), h)
            coefficient = apply(form(weights, 1), h)[idx]
            result += F(-4 * coefficient, 12 * trace(x, y)) * (
                word(u, v, ordered) - word(v, u, ordered)
            )
        values.append(result)
    assert sum(values) == expected
    assert sorted(values) == sorted([expected / 5] * 4 + [expected / 10] * 2)
    print(family, "charged dimension", len(dual), "paths", *(str(x) for x in values))
    print("linear split on the first Laurent coefficient of R2", sum(values))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check("SO", F(-40, 3))
    check("Sp", F(40, 3))
    check("SU", F(20, 3))
