"""The eight dotted product reductions and their relation to two-loop dressings."""

from fractions import Fraction
from pathlib import Path
from birth import cayley, cyclic, spin_zero, substitute
from classify import project
from couplings import add
from fermat import action, basis, loop, scaled, tree
from leigh import derivative, multiply
from ordered18 import apply, opposite, stacked
from overlap import corrected, images
from short_pairs import (
    FLAVOURS,
    G,
    H,
    M,
    S,
    V,
    W,
    curl,
    gain,
    order,
    parity,
    plus,
    scalar,
    words,
)
from traces18 import echelon, eliminate, integral, shift


def proj(v):
    return spin_zero(parity(v, -1))


def total(cols):
    x = {}
    for c in cols:
        add(x, 1, c)
    return x


def orbit(c):
    return total(cyclic(c))


def jet(i):
    x = words(
        (12, "XAAL+"),
        (-12, "XXX+A"),
        (3, "XX X+A"),
        (4, "XX+ XA"),
        (-12, "XAL+A"),
    )
    return parity(substitute(x, order(i)), 1)


def lower():
    e = jet(0)
    assert action(e, 4, tree) == scaled(-12, cayley("X", "X+"))
    assert not action(plus(e, Fraction(1, 5), derivative(W(0), 1)), 4, tree)
    h = echelon([integral(tree(q, 4)) for q in basis((2, 0, 2, 1), 3, (2, 0, 0))])
    f = multiply(derivative(scalar(0, 0), 1), S)
    b = multiply(G(0), curl(G(0)))
    assert gain(h, [f, b]) == 2
    assert not gain(h, [plus(plus(action(e, 4, loop), -8, f), 48, b)])
    print("Jet source. Cayley coefficient -12 and first coefficients 8, -48.")


def mixed(i, j):
    return [
        proj(v)
        for v in (
            multiply(derivative(G(j), 2), H(i, j)),
            multiply(G(i, 2), jet(j)),
            scaled(Fraction(-1, 2), multiply(derivative(scalar(j, j), 2), V(i))),
        )
    ]


def neutral():
    t = scalar(0, 0)
    g, h = G(0), G(0, 2)
    f = scaled(Fraction(1, 2), derivative(t, 2))
    d = derivative(g, 2)
    return [
        proj(v)
        for v in (
            multiply(f, V(0)),
            multiply(d, W(0)),
            multiply(d, M(0, 0, 1)),
            multiply(f, multiply(S, g)),
            multiply(d, multiply(t, S)),
            multiply(d, multiply(h, g)),
        )
    ]


def corrections():
    blocks = [[], [], []]
    for line in Path(__file__).with_name("corrections.txt").read_text().splitlines():
        j, x, s = line.split(" ", 2)
        blocks[int(j)].append((Fraction(x), s))
    assert list(map(len, blocks)) == [4, 27, 25]
    return [proj(orbit(words(*b))) for b in blocks]


def exceptional(r, m, space, key):
    """A tree identity that starts an ancestor of hbar times a primitive."""
    x = r[0][0]
    w, t = r[1]
    e = x.proj(orbit(corrected((0, 0))[2]))
    assert e and not gain(echelon(x.rel), [e]) and not apply(m[0], e, 0)
    early = apply(m[0], e, 1)
    assert early and not gain(echelon(t.constraints(True)), [early])
    z = shift(early, 1)
    _, cycles, piv = stacked(r, m, 1, 3, carry="all")
    assert gain(piv, [z]) == 1
    for p in (3, 2):
        for col in r[p][1].rel:
            eliminate(piv, shift(col, p))
    sol = opposite(piv, z)
    a = project(sol, 1)
    assert plus(early, 1, apply(m[1], a, 0)) == {}
    first = echelon(w.rel + [project(v, 1) for v in cycles])
    assert not gain(first, [plus(a, -4, key)])
    assert not gain(space.den, [plus(a, -4, key)])
    # Any other word lift of a differs by an identity.
    tree_base = echelon(t.spin + [integral(apply(m[1], c, 0)) for c in w.rel])
    assert gain(tree_base, [early]) == 1
    print(
        "Exceptional identity. First correction 4 times the cyclic difference, tree obstruction rank 1."
    )


def neutral_checks(r, m, space, later):
    w, t = r[1]
    u, v = r[2]
    a, b, c, p, q, f = neutral()
    src = [w.proj(x) for y in (a, b, c) for x in cyclic(y)]
    tar = [v.proj(x) for y in (p, q, f) for x in cyclic(y)]
    fs = [apply(m[1], x, 1) for x in src]
    expected = [
        v.proj(x)
        for y in (scaled(16, p), plus(scaled(16, q), 48, f), plus(scaled(-8, q), 24, f))
        for x in cyclic(y)
    ]
    assert not gain(echelon(t.constraints(True)), [apply(m[1], x, 0) for x in src])
    diff = plus(p, -1, q)
    more = [v.proj(x) for x in cyclic(plus(diff, 3, f))]
    first, ca, cb = corrections()
    assert not gain(
        echelon(v.spin), [plus(apply(m[2], u.proj(first), 0), 1, v.proj(orbit(diff)))]
    )
    for finite, n in [(False, 8), (True, 5)]:
        h = echelon(v.constraints(finite) + [integral(x) for x, y in m[2]])
        assert not gain(h, [plus(x, -1, y) for x, y in zip(fs, expected, strict=True)])
        assert gain(h, tar) == gain(h, fs) == n
        assert gain(h, fs[:6]) == (5 if finite else 6)
        assert gain(h, more) == (0 if finite else 3)
    aa = w.proj(orbit(plus(a, -1, b)))
    bb = w.proj(orbit(plus(a, 2, c)))
    for z, k in [(aa, ca), (bb, cb)]:
        corr = u.proj(k)
        assert not gain(
            echelon(v.constraints(True)),
            [plus(apply(m[1], z, 1), 1, apply(m[2], corr, 0))],
        )
        assert not gain(echelon(r[3][1].constraints(True)), [apply(m[2], corr, 1)])
    singles = [w.proj(x) for x in cyclic(plus(a, 2, c))]
    assert not gain(space.den, [plus(s, Fraction(-1, 3), bb) for s in singles])
    assert not gain(space.den, [plus(s, Fraction(4, 9), bb) for s in later])
    assert gain(space.den, [aa, bb]) == space.result[1] == 2
    assert not gain(space.broad, [aa, bb])
    assert not gain(echelon(w.constraints(True) + space.z), [aa, bb] + singles + later)
    exceptional(r, m, space, aa)
    print(
        "Neutral. Nine targets 8 to 5, six first images 6 to 5. Completed square coefficient -4/9."
    )
    return bb


def check(i, r, m, space):
    w, t = r[1]
    v = r[2][1]
    _, later = images(i, r, m)
    assert gain(space.den, later) == 1
    tree_base = echelon(t.constraints(True))
    tail = stacked(r, m, 2, 3, True)[2]
    joint = echelon(v.spin + [integral(x) for x, y in m[2]])
    test = [(0, 1)] if i == 3 else [(j, j) for j in FLAVOURS]
    source = []
    for j, k in test:
        cols = [w.proj(y) for y in mixed(j, k)]
        x = total(cols)
        assert not gain(tree_base, [apply(m[1], y, 0) for y in cols])
        assert not gain(tail, [shift(apply(m[1], x, 1), 2)])
        ims = [apply(m[1], y, 1) for y in cols]
        assert gain(joint, ims) == 2 and not gain(joint, [total(ims)])
        assert all(gain(joint, [y]) == 1 for y in ims)
        source.append(x)
    assert gain(space.den, source) == 1
    assert not gain(space.broad, source)
    assert not gain(echelon(w.constraints(True) + space.z), source + later)
    if i == 0:
        bb = neutral_checks(r, m, space, later)
        assert not gain(space.den, [plus(z, Fraction(-1, 3), bb) for z in source])
    else:
        assert gain(space.broad, later) == 1
        assert gain(space.den, source + later) == space.dim == 2
    print(
        "Dotted",
        w.ph,
        "jet family and mixed two-loop operation",
        gain(space.den, source + later),
        flush=True,
    )
