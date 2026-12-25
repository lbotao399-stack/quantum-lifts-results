"""Dotted representatives and the finite boundary for the neutral cubic doublet."""

from fractions import Fraction
from birth import spin_zero, substitute
from contacts import check_pair, check_tree, concrete, full
from couplings import add
from fermat import action, tree, scaled, operators
from leigh import multiply, normal
from ordered18 import stacked
from short_pairs import (
    H,
    S,
    gain,
    lower_correction,
    order,
    parity,
    plus,
    words,
)
from singlets import rotate
from traces18 import shift


def insert_bilinear(x):
    """Replace the one L+ by the traceless part of L-L+ before spin projection."""
    z = {}
    for w, c in x.items():
        assert sum(k == 7 for t in w for k, p, m in t) == 1
        for i, t in enumerate(w):
            for j, (k, p, m) in enumerate(t):
                if k != 7:
                    continue
                assert p == 1 and m == 0
                pair = ((7, 0, 1), (7, 1, 0))
                for terms, r in [
                    ((t[:j] + pair + t[j + 1 :],), 1),
                    ((t[:j] + t[j + 1 :], pair), Fraction(-1, 4)),
                ]:
                    if len(terms[0]) == 1:
                        continue
                    u, a = normal(w[:i] + terms + w[i + 1 :])
                    if a:
                        # An auxiliary odd parameter on the right of the insertion
                        # must pass the remaining fermions.
                        e = (-1) ** sum(
                            3 <= h < 6
                            for tr in w[i + 1 :] + (t[j + 1 :],)
                            for h, _, _ in tr
                        )
                        add(z, e * c * r * a, {u: 1})
    return spin_zero(parity(z, 1))


def singlets(v):
    tags = ("XL-L-L++", "XL-L+L+-", "XL-L+-L+", "XL+L-L+-", "XL+L--L+", "XL+L+L--")
    a = (4, 7, 9, -2, -9, -5)
    b = (0, 12, 12, 0, -12, -12)
    target = spin_zero(multiply(S, words((1, "XL-L+"))))
    cols = []
    for raw, coeff, factor in zip(v, (a, b, b), (-32, -32, -32), strict=True):
        x = insert_bilinear(raw)
        y = spin_zero(parity(words(*zip(coeff, tags, strict=True)), 1))
        check_pair(x, y, scaled(factor, target))
        cols.append([x, y])
    out = []
    for pair in cols[1:]:
        x, y = [plus(a, -1, b) for a, b in zip(cols[0], pair, strict=True)]
        full([x, y], 1, {0: action(x, 4, tree)})
        out.append(x)
    return target, out


def high(x, second=False):
    # The eigenvalues of J_- J_+ above spin 1/2 are 3 and 8.
    for eigen in (3, 8) if second else (3,):
        x = plus(x, Fraction(-1, eigen), rotate(rotate(x, True), False))
    return parity(x, -1)


def doublet():
    x = high(
        words(
            (2, "XL+ AL-L+"),
            (-2, "XAL+ L-L+"),
            (-2, "XL-L+ AL+"),
            (1, "XX XL-L++"),
            (-4, "XXXL-L++"),
            (2, "XXX-L+L+"),
            (4, "XXX+L-L+"),
        )
    )
    y = high(words((12, "L-L-L+L++"), (-12, "L-L+L-L++")), True)
    check_tree(x)
    full([x, y], -1, {0: action(x, 4, tree)})
    return [x, y]


def boundary(rows, previous, matrix, old):
    """Test the identity modulo actual boundaries, before removing products."""
    v, correction = old
    a = parity(plus(v[1], 2, v[0]), -1)
    b = high(plus(correction[1], 2, correction[0]))
    full([a, b], -1, {0: action(a, 4, tree)})
    right = concrete([a, b], "scalar", (0, 0))
    left = concrete([H(0, 0), lower_correction(0, 0, "H")], "G", 0)
    delta = [plus(x, -1, y) for x, y in zip(left, right, strict=True)]
    z = doublet()
    for j, item in enumerate(z):
        add(delta[j + 1], -120, item)
        add(delta[j + 1], -72, substitute(item, order(1)))
    col = {}
    for p, x in enumerate(delta):
        col.update(shift(rows[p][0].proj(x), p))
    pivots = stacked(previous, matrix, finite=True)[2]
    assert not gain(pivots, [col])
    assert (
        gain(
            pivots, [shift(rows[1][0].proj(z[0]), 1) | shift(rows[2][0].proj(z[1]), 2)]
        )
        == 1
    )
    print("Neutral identity modulo full boundaries with coefficients 120 and 72.")


def short_targets():
    old = operators()
    target, inputs = singlets(old[0])
    return old, target, inputs
