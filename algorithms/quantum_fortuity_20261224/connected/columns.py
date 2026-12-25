"""Explicit lower factors and every separated candidate used at level eighteen."""

from functools import cache

from contour import YZ, D, K, U, V, W, exchange, intermediate, residue, symmetric

from birth import cyclic
from fermat import action, character, operators, scaled, tree
from flavours import extra
from leigh import multiply
from partners18 import flavour_sum
from short_pairs import G, curl, parity, plus, words
from singlets import five, rotate


def col(*a):
    return words(*[(1, z) if isinstance(z, str) else z for z in a])


def even(v):
    return plus(v, 1, exchange(v))


def alternating(v):
    return flavour_sum(v, -1)


def pair(v, w):
    """Singlet of two right doublets, both specified at their highest weights."""
    z = plus(multiply(rotate(v, False), w), -1, multiply(v, rotate(w, False)))
    assert not rotate(z, True) and not rotate(z, False)
    return z


bilinears = [col("XX"), YZ]
cubic = col("XYZ", (-1, "XZY"))
odd_w = plus(W, -1, exchange(W))
stress = col(
    (3, "FL+"),
    (-1, "XA+"),
    (2, "X+A"),
    (-1, "YB+"),
    (2, "Y+B"),
    (-1, "ZC+"),
    (2, "Z+C"),
)
quartics = [
    col("YY ZZ"),
    col("YZ YZ"),
    col("YZYZ"),
    col("XX XX"),
    even(col("XY YY")),
    col("XX YZ"),
    col("XY XZ"),
    even(col("XYXZ")),
    col("XL-L+", (-1, "XL+L-")),
]
right = [
    symmetric(col("XX XL+")),
    symmetric(col("XY ZL+")),
    symmetric(col("XYZL+", "XL+ZY")),
]
first12 = alternating(residue(odd_w, U))
second12 = alternating(
    col((6, "YCBZ"), (6, "XYBA"), (-1, "XA ZC"), (-3, "XZ AC"), (-3, "XB YA"))
)
charged = col("XYXAY", (-1, "XYXYA"))


@cache
def level11():
    (x, y, z), _ = operators()
    return parity(even(plus(plus(scaled(4, x), 1, y), 1, z)), -1)


def level14():
    # The first five undotted terms and first dotted term work universally.
    stable = [
        multiply(U, bilinears[0]),
        even(multiply(cyclic(U)[1], col("XY"))),
        multiply(U, YZ),
        even(multiply(cyclic(U)[1], col("ZZ"))),
        even(residue(cyclic(K)[2], cyclic(U)[1])),
    ]
    more = [
        even(intermediate()),
        even(residue(cyclic(D)[2], cyclic(U)[1])),
        residue(odd_w, second12),
        even(parity(five()[0][2], -1)),
        even(parity(extra((2, 1, 1))[0], -1)),
    ]
    dotted = [pair(stress, G(0)), curl(level11())]
    return stable, more, dotted


def level18():
    stable, more, dotted = level14()
    products = [multiply(U, q) for q in quartics]
    products.extend([multiply(odd_w, K), multiply(cubic, first12)])
    products.extend(multiply(j, stable[-1]) for j in bilinears)
    products.extend(pair(stress, q) for q in right)
    nested = symmetric(residue(cyclic(odd_w)[2], residue(charged, cyclic(U)[1])))
    safe = [multiply(odd_w, q) for q in (V, D)] + [multiply(cubic, second12)]
    safe.extend(multiply(j, q) for j in bilinears for q in more[:3])
    unknown = [multiply(j, q) for j in bilinears for q in more[3:] + dotted[1:]]
    groups = [[symmetric(v) for v in row] for row in (products, safe, unknown)]
    assert list(map(len, groups)) == [16, 9, 6]
    assert len(nested) == 96
    return *groups, nested


def run():
    for v in [
        *quartics,
        *bilinears,
        cubic,
        stress,
        *right,
        U,
        K,
        odd_w,
        charged,
        first12,
    ]:
        assert not action(v, 4, tree)
    assert parity(charged, -1) == charged
    assert {character(w) for w in charged} == {(1, 2, 0)}
    assert symmetric(stress) == scaled(6, stress)
    assert alternating(second12) == scaled(6, second12)
    assert parity(second12, 1) == second12
    for group in level14():
        for v in group:
            assert parity(v, -1) == v and exchange(v) == v
    stable, safe, other, nest = level18()
    for v in stable + safe + other + [nest]:
        assert parity(v, -1) == v and symmetric(v) == scaled(6, v)
        assert len({character(w) for w in v}) == 1
    print(
        "Product columns at large colour, extra protected, extra allowed",
        len(stable),
        len(safe),
        len(other),
    )
    print("Additional universal nested state", len(nest), "terms")
