"""Twenty-one independent second pairs before trace identities and the twelfth product."""

from fractions import Fraction
from itertools import permutations

from birth import cyclic, substitute
from cayley import collect
from couplings import P, T, add
from fermat import action, character, combination, loop, scaled, tree
from leigh import derivative, multiply
from ordered18 import apply, first, interval, stacked
from singlets import five, rotate, single
from traces18 import echelon, integral, modulo, rank, reverse, shift


def flavour_sum(v, sign):
    out = {}
    for g in permutations(range(3)):
        parity = sum(i > j for k, i in enumerate(g) for j in g[k + 1 :])
        add(out, sign**parity, substitute(v, g))
    return out


def single_trace(sign):
    # Tr(XYZ [X,A] [Z,C]) in the physical variables.
    return flavour_sum(
        collect([(-1, "XYZXAZC"), (1, "XYZXACZ"), (1, "XYZAXZC"), (-1, "XYZAXCZ")]),
        -sign,
    )


def middle_square():
    # -Tr(XYZ [Y,B]^2) in the physical variables. A factor of i per dual.
    return flavour_sum(
        collect([(1, "XYZYBYB"), (-1, "XYZYBBY"), (-1, "XYZBYYB"), (1, "XYZBYBY")]), 1
    )


def jet(w):
    return combination([(1, w)], check=False)


def bracket(w):
    return add(jet(w + "L-L+"), -1, jet(w + "L+L-"))


def curl(f, w, on_first):
    m, p = jet(w + "L-"), jet(w + "L+")
    if on_first:
        return add(multiply(derivative(f, 1), m), -1, multiply(derivative(f, 2), p))
    return multiply(f, add(derivative(m, 1), -1, derivative(p, 2)))


def partners(sign):
    yz = collect([(1, "YZ")])
    cols = (
        multiply(P, yz),
        multiply(T, yz),
        curl(jet("L-L+"), "XYZ", False),
        curl(jet("L-L+"), "XYZ", True),
        curl(bracket("X"), "YZ", True),
        curl(bracket("XY"), "Z", False),
    )

    def linear(values):
        answer = {}
        for a, col in zip(values, cols, strict=True):
            add(answer, a, col)
        return flavour_sum(answer, -sign)

    if sign == 1:
        # The two placements of the derivative differ by a minus on page two.
        yield single_trace(1), linear((0, 0, Fraction(32, 3), 0, 0, 0))
    else:
        yield single_trace(-1), linear((2, 0, 0, Fraction(-32, 3), 4, 16))
        yield (
            middle_square(),
            linear(
                (
                    Fraction(13, 2),
                    Fraction(21, 2),
                    Fraction(56, 3),
                    Fraction(8, 3),
                    -8,
                    52,
                )
            ),
        )


def sources(u):
    if u.sign == -1:
        for name in ("XX", "XY", "XZ", "YY", "YZ", "ZZ"):
            j = collect([(1, name)])
            for v, z in zip(
                cyclic(multiply(single, j)), cyclic(multiply(P, j)), strict=True
            ):
                if character(next(iter(v))) == u.ph:
                    yield v, scaled(Fraction(16, 3), z)
    if u.ph == (1, 1, 1):
        yield from partners(u.sign)


def typed(v, sign):
    rev = {}
    for w, c in v.items():
        t, s = reverse(w)
        add(rev, s * sign * c, {t: 1})
    assert v == rev
    assert not action(v, 4, tree)
    assert not rotate(v, True) and not rotate(v, False)


def check(rows, matrix, ru, rf):
    """Verify the entire outgoing rank increment and its explicit basis."""
    u, q = rows[0][0], rows[2][1]
    pairs = list(sources(u))
    for finite, r in ((False, ru), (True, rf)):
        diag, d = first(rows, matrix, finite)
        gain = r - sum(diag) - sum(d)
        early = interval(rows, matrix, 0, 2, finite) - sum(diag[:3]) - sum(d[:2])
        assert gain == early == (0 if finite else len(pairs))
    if not pairs:
        return 0
    univ = stacked(rows, matrix, 1, 2)[2]
    tree_only = stacked(rows, matrix, 2, 2, True)[2]
    finite = stacked(rows, matrix, 1, 2, True)[2]
    targets = []
    for a, b in pairs:
        typed(a, u.sign)
        typed(b, u.sign)
        assert not action(b, 4, loop)
        # The middle component is D_1 a. Subtract the proposed last target.
        # Being in the image with input rows 1,2 supplies both corrections.
        diff = shift(apply(matrix[0], u.proj(a), 1), 1)
        z = shift(q.proj(b), 2)
        targets.append(integral(z))
        assert not modulo(univ, [integral(add(diff, -1, z))])
    assert rank(modulo(univ, targets)) == rank(modulo(tree_only, targets)) == len(pairs)
    assert not modulo(finite, targets)
    if u.sign == 1:
        derivative = flavour_sum(
            add(curl(jet("L-L+"), "XYZ", False), 1, curl(jet("L-L+"), "XYZ", True)), -1
        )
        assert not modulo(univ, [integral(shift(q.proj(derivative), 2))])
    return len(pairs)


def last_product(u, base, ancestors, products, closed):
    """A C- product of lower survivors in the new extension quotient at order two."""
    if u.sign != -1 or u.ph != (1, 1, 1):
        return
    v = collect(
        [
            (3, "YC ZZ"),
            (4, "YZ ZC"),
            (-4, "YZ YB"),
            (-3, "YY ZB"),
            (12, "YYZB"),
            (-12, "YZZC"),
        ]
    )
    w = collect([(1, "XBY"), (-1, "XYB")])
    f = five()[0][0]
    yz = collect([(1, "YZ")])
    for col, slots, length in ((v, 5, 4), (w, 4, 3), (f, 7, 5), (yz, 2, 2)):
        phase = character(next(iter(col)))
        assert not modulo(echelon(closed(slots, 0, 0, length, phase)), [col])
    extra = flavour_sum(add(multiply(v, w), -2, multiply(f, yz)), 1)
    t = integral(u.proj(extra))
    b = echelon(ancestors[1])
    d = echelon(ancestors[2])
    assert not modulo(b, modulo(base, [t]))
    assert not modulo(echelon(products), modulo(base, [t]))
    selected = cyclic(multiply(single, yz))
    # The five columns stay independent before removing actual products.
    five_cols = [integral(u.proj(k)) for k in selected + [single_trace(-1), extra]]
    assert rank(modulo(d, modulo(base, five_cols))) == 5
    combination = add(scaled(240, middle_square()), 144, single_trace(-1))
    for k in selected:
        add(combination, -588, k)
    add(combination, -7, extra)
    assert not modulo(d, modulo(base, [integral(u.proj(combination))]))
