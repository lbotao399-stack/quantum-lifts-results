"""The nine completions whose undotted projection alone has a product replacement."""

from fractions import Fraction
from birth import substitute, spin_zero
from census import clear
from contacts import insertion
from fermat import action, first_correction, scaled, tree, loop
from leigh import multiply
from ordered18 import apply, matrices, obstruction, spaces, stacked
from primary18 import derivative_columns
from products18 import pairs
from short_pairs import G, L, V, curl, gain, parity, plus, scalar, words
from singlets import single
from traces18 import WIDTH, echelon, eliminate, shift
from twined import PHASES


def put(x, y, key):
    return plus(multiply(y, scalar(*key)), 1, insertion(x, "scalar", key))


def tree_identity(key):
    # DRESSING.md, including the substitution Y=X in the whole expression.
    k = words(
        (1, "XY XAAA"),
        (4, "XAXAYA"),
        (4, "XAY XAA"),
        (-2, "XAYXAA"),
        (-2, "XYAXAA"),
        (2, "XYAAXA"),
        (-2, "XXYAAA"),
        (2, "XAXAAY"),
        (-2, "XXAAYA"),
        (2, "XXAA YA"),
    )
    if key == (0, 0):
        k = substitute(k, (0, 0, 2))
    else:
        assert key == (0, 1)
    return parity(k, -1)


def corrected(key):
    """Return the undotted and first rows before and after the replacement."""
    j = scalar(*key)
    x = single
    y = plus(first_correction(4), Fraction(1, 3), curl(V(0)))
    a = multiply(x, j)
    c = plus(put(x, y, key), Fraction(-2, 3), multiply(L(*key), curl(G(0))))
    rho = scaled(
        Fraction(1, 3),
        plus(
            multiply(curl(action(V(0), 4, tree)), j),
            -2,
            multiply(action(L(*key), 4, tree), curl(G(0))),
        ),
    )
    assert plus(action(a, 4, loop), 1, action(c, 4, tree)) == rho
    assert spin_zero(parity(c, -1)) == c
    k = tree_identity(key)
    bx = words((1, "XAA"))
    by = words((4, "A+L-"), (-4, "A-L+"))
    b = multiply(bx, scalar(0, 0))
    first = put(bx, by, (0, 0))
    tail = put(b, first, key)
    initial = multiply(b, j)
    for source, correction in [(bx, by), (b, first), (initial, tail)]:
        assert not action(source, 4, tree)
        assert not plus(action(source, 4, loop), 1, action(correction, 4, tree))
    e = plus(plus(a, Fraction(1, 4), initial), Fraction(-1, 3), action(k, 4, tree))
    u = plus(plus(c, Fraction(1, 4), tail), Fraction(-1, 3), action(k, 4, loop))
    assert not action(e, 4, tree)
    assert plus(action(u, 4, tree), 1, action(e, 4, loop)) == rho
    return a, c, e, u, rho


def cut(rows, m):
    """Output quotient through the first dotted row, allowing all later rows."""
    h = stacked(rows, m, 2, 3, False)[2]
    for p in (0, 1):
        for rel in rows[p][1].spin:
            eliminate(h, shift(rel, p))
        for rel in rows[p][0].rel:
            eliminate(h, obstruction(m, p, rel))
    w = rows[1][0]
    for col in derivative_columns(w, 7, 1, True, 2) + list(pairs(w, 1)):
        eliminate(h, obstruction(m, 1, col))
    return h


def extensions(r, m):
    """Input calculation. Allow identities in the undotted row before projection."""
    _, ks, pi = stacked(r, m, 1, 3, False, carry="all")
    for col in r[0][0].rel:
        y = eliminate(pi, obstruction(m, 0, col))
        if y:
            ks.append(y)
    return [{i - WIDTH: v for i, v in x.items() if i // WIDTH == 1} for x in ks]


def images(i, r, m):
    w, t = r[1]
    key = (0, 0) if i == 0 else (0, 1)
    xs = corrected(key)
    ps = [(0, 1, 2), (1, 2, 0), (2, 0, 1)] if i == 0 else [(1, 0, 2)]
    residuals = []
    later = []
    tail = stacked(r, m, 2, 3, False)[2]
    src = r[0][0]
    for perm in ps:
        a, b, identity, first, z = [
            row.proj(substitute(y, perm))
            for row, y in zip((src, w, src, w, t), xs, strict=True)
        ]
        assert not gain(echelon(src.rel), [identity])
        assert not gain(echelon(t.constraints(True)), [z])
        assert not gain(
            echelon(t.spin),
            [plus(plus(apply(m[0], a, 1), 1, apply(m[1], b, 0)), -1, z)],
        )
        # Both the operation and the extended replacement admit full universal
        # corrections after their first variations have been accounted for.
        for y in (b, first):
            assert not gain(tail, [shift(apply(m[1], y, 1), 2)])
        residuals.append(shift(z, 1))
        later.append(first)
    return residuals, later


def check():
    for i, mult in ((0, 1), (3, 6)):
        r = spaces(-1, PHASES[i], 7)
        m = matrices(r)
        w, t = r[1]
        residuals, later = images(i, r, m)
        h = cut(r, m)
        assert gain(h, residuals) == 1
        for first, z in zip(later, residuals, strict=True):
            # Preserve the exact relative scales in this equality.
            q = shift(apply(m[1], first, 0), 1) | shift(apply(m[1], first, 1), 2)
            assert not gain(h, [plus(z, -1, q), plus(z, -1, residuals[0])])
        ext = extensions(r, m)

        def denominator(cap):
            return echelon(
                w.constraints(True)
                + ext
                + derivative_columns(w, 7, 1, True, cap)
                + list(pairs(w, 1, cap))
            )

        assert gain(denominator(2), later) == 1
        assert gain(denominator(0), later) == int(i == 3)
        print(
            "Overlap",
            w.ph,
            "columns",
            len(later),
            "rank by inputs and outputs",
            1,
            1,
            "beyond ordinary classical products",
            int(i == 3),
            "multiplicity",
            mult,
        )
        clear()
    print(
        "First seen after removing the undotted product",
        1 + 6,
        "total primitive rank of the completed operations",
        9 + 1 + 6,
    )
