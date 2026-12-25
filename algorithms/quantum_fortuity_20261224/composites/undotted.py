"""One formula for all 27 primitive undotted reductions with a classical product."""

from fractions import Fraction
from itertools import permutations
from birth import cayley, substitute, spin_zero
from couplings import P
from fermat import action, tree, loop, basis, identities, character, scaled
from leigh import derivative, multiply
from ordered18 import apply, stacked
from products18 import closed
from short_pairs import (
    M,
    S,
    words,
    plus,
    products,
    doublet_pair,
    scalar,
    gain,
    parity,
    BILINEARS,
    FLAVOURS,
)
from singlets import single
from traces18 import echelon, integral, shift


D = words((1, "XAY"), (-1, "XYA"))
PAIR = words((1, "XAXAY"), (1, "XXAYA"), (-1, "XYXAA"), (1, "XYAXA"))
U = words(
    (12, "XAXAY"),
    (-12, "XYXAA"),
    (12, "XYAXA"),
    (-4, "XA XAY"),
    (-3, "XX YAA"),
    (-4, "XYA XA"),
)


def mixed_image(i, j):
    x, y = "XYZ"[i], "XYZ"[j]
    v = words(
        (1, x + y + "L-L+"),
        (-1, x + y + "L+L-"),
        (1, y + x + "L-L+"),
        (-1, y + x + "L+L-"),
    )
    return plus(
        plus(scaled(-4, multiply(scalar(i, j), S)), -12, doublet_pair(i, j)), 12, v
    )


def mixed_checks():
    for i, j in BILINEARS:
        phi = character(next(iter(M(i, j))))
        c = (phi[1] + 2 * phi[2]) % 3
        h = echelon([integral(tree(w, 4)) for w in basis((2, c, 1, 1), 3, phi)])
        z = mixed_image(i, j)
        assert gain(h, [z]) == 1
        assert not gain(h, [plus(action(M(i, j), 4, loop), -1, z)])
        assert not action(z, 4, tree)
        rel = identities((5, c, 0, 0), 5, 4, phi)
        assert not gain(echelon(list(map(integral, rel))), [action(M(i, j), 4, tree)])


def image():
    # A universal tree cycle representing the finite first image.
    return plus(scaled(24, action(PAIR, 4, loop)), -64, multiply(D, S))


def lower():
    mixed_checks()
    ph = (0, 1, 0)
    assert all(parity(v, -1) == v for v in (D, PAIR, U))
    assert not action(D, 4, tree) and not action(D, 4, loop)
    assert not action(PAIR, 4, tree)
    assert plus(D, 1, substitute(D, (2, 1, 0))) == action(words((1, "YF")), 4, tree)
    a = action(U, 4, tree)
    assert a == scaled(12, plus(cayley("X", "AY"), -1, cayley("X", "YA")))
    assert a and not gain(
        echelon(list(map(integral, identities((7, 1, 0, 0), 6, 4, ph)))), [a]
    )
    delta = action(U, 4, loop)
    assert action(delta, 4, tree) and not action(image(), 4, tree)
    data = []
    for p in (1, 2):
        w = (7 - 3 * p, 1, p, p)
        data += identities(w, 6 - p, 4, ph)
        data += [tree(v, 4) for v in basis(w, 5 - p, ph)]
    h = echelon(list(map(integral, data)))
    assert not gain(h, [plus(delta, -1, image())])
    pd = list(products(4, 1, 1, 5, ph, 0))
    deriv = [derivative(q, 2) for q in closed(4, 1, 0, 5, ph, True, 0)]
    terms = [spin_zero(x) for x in pd + deriv]
    assert (gain(h, terms), gain(h, terms + [delta])) == (5, 6)
    # Keep both later equations when testing the sum of the two first lifts.
    joint = echelon(
        list(
            map(
                integral,
                identities((4, 1, 1, 1), 5, 4, ph)
                + identities((1, 1, 2, 2), 4, 4, ph)
                + [tree(t, 4) for t in basis((1, 1, 2, 2), 3, ph)]
                + [tree(t, 4) | loop(t, 4) for t in basis((4, 1, 1, 1), 4, ph)],
            )
        )
    )
    p = substitute(P, (1, 0, 2))
    total = plus(U, 1, substitute(U, (2, 1, 0)))
    one = substitute(single, (1, 0, 2))
    assert gain(joint, [p]) == 1
    assert not gain(
        joint,
        [
            plus(action(total, 4, loop), -128, p),
            plus(action(one, 4, loop), Fraction(-16, 3), p),
        ],
    )
    print(
        "First target beyond classical products and derivatives 5 to 6. Second coefficients 128 and 16/3."
    )


def check(i, rows, m, space):
    u, t = rows[0]
    w, h = rows[1]
    tbase = echelon(t.constraints(True))
    tail = stacked(rows, m, 1, 3, True)[2]
    boundaries = [integral(a) for a, b in m[1]]
    finite = echelon(h.constraints(True) + boundaries)
    universal = echelon(h.constraints(False) + boundaries)
    sources = {}
    targets = []
    differences = []
    for perm in permutations(FLAVOURS):
        for key in BILINEARS:
            j = scalar(*key)
            y = perm[1]
            if character(next(iter(multiply(substitute(U, perm), j)))) != u.ph:
                continue
            d = substitute(D, perm)
            z = substitute(U, perm)
            left = multiply(j, z)
            right = scaled(4, multiply(d, M(*key)))
            src = plus(left, 1, right)
            x = u.proj(src)
            assert not gain(tbase, [apply(m[0], x, 0)])
            assert not gain(tail, [shift(apply(m[0], x, 1), 1)])
            f = h.proj(multiply(j, substitute(image(), perm)))
            b = h.proj(scaled(4, multiply(d, mixed_image(*key))))
            # Both isolated leading summands lift and their images cancel.
            f0 = apply(m[0], u.proj(left), 1)
            b0 = apply(m[0], u.proj(right), 1)
            assert not gain(finite, [plus(f, -1, f0), plus(b, 1, b0), plus(f, -1, b)])
            assert gain(finite, [f]) == 1 and gain(universal, [f, b]) == 2
            targets.append(f)
            differences.append(plus(f, -1, b))
            sources.setdefault((y, key), []).append(x)

    sums = []
    diffs = []
    comparisons = []
    for (y, key), (a, b) in sources.items():
        power = multiply(
            scalar(*key), substitute(single, (y, (y + 1) % 3, (y + 2) % 3))
        )
        q = u.proj(power)
        both = plus(a, 1, b)
        comparisons.append(plus(both, -24, q))
        sums.append(both)
        diffs.append(plus(a, -1, b))
        assert gain(space.den, [both]) == int(y not in key)
    assert not gain(space.den, comparisons)
    assert not gain(space.broad, sums + diffs)
    assert not gain(echelon(u.constraints(True) + space.z), sums + diffs)
    n = len(sources)
    assert gain(finite, targets) == gain(universal, differences) == n
    expected = {0: (3, 0), 1: (3, 3), 3: (2, 1)}[i]
    assert (gain(space.den, diffs), gain(space.den, sums)) == expected
    assert gain(space.den, diffs + sums) == sum(expected) == space.result[1]
    print(
        "Undotted",
        u.ph,
        "first-image differences before identities",
        n,
        "primitive differences and sums",
        expected,
        flush=True,
    )
