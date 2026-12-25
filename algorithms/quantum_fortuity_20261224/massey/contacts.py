"""Explicit corrections and checks on actual trace words, without solving a matrix."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from birth import spin_zero, substitute
from couplings import P, add
from fermat import (
    action,
    tree,
    loop,
    scaled,
    first_correction,
    second_correction,
    character,
    identities,
)
from leigh import normal, ferm, deg, multiply
from short_pairs import (
    BILINEARS,
    FLAVOURS,
    G,
    H,
    L,
    S,
    V,
    V1,
    curl,
    doublet_pair,
    gain,
    lower_correction,
    order,
    parity,
    plus,
    scalar,
)
from singlets import single, rotate
from traces18 import integral, echelon


def replace_dual(x, fl, block, odd):
    """Insert in place of the dual of flavour fl, moving the right factor in."""
    out = {}
    for w, c in x.items():
        for i, t in enumerate(w):
            for j, (k, p, m) in enumerate(t):
                if k != fl + 3:
                    continue
                assert not p and not m
                sign = (-1) ** (
                    odd
                    * sum(ferm[b] for q in w[i + 1 :] + (t[j + 1 :],) for b, g, h in q)
                )
                for r, frag in block:
                    v, s = normal(w[:i] + (t[:j] + frag + t[j + 1 :],) + w[i + 1 :])
                    if s:
                        add(out, r * c * s * sign, {v: 1})
    return out


def insertion(x, kind, item):
    """A choice of tree primitive cancelling the triangle across a product."""
    if kind == "scalar":
        out = {}
        for i, j in [item, item[::-1]]:
            b = [
                (1, ((j, 0, 1), (7, 1, 0))),
                (-1, ((7, 1, 0), (j, 0, 1))),
                (-1, ((j, 1, 0), (7, 0, 1))),
                (1, ((7, 0, 1), (j, 1, 0))),
            ]
            add(out, 1, replace_dual(x, i, b, False))
        return out
    if kind == "G":
        pairs = [(2, (7, 2, 0), (7, 0, 1)), (-1, (7, 1, 1), (7, 1, 0))]
    else:
        assert kind == "curl"
        pairs = [
            (Fraction(-8, 3), (7, 2, 0), (7, 0, 2)),
            (Fraction(2, 3), (7, 1, 1), (7, 1, 1)),
        ]
    b = [(r, t) for r, a, end in pairs for t in [(a, end), (end, a)]]
    return replace_dual(x, item, b, True)


def concrete(xs, kind, item):
    """Check the ordinary product and the explicit correction term by term."""
    if kind == "scalar":
        a = scalar(*item)
    else:
        a = G(item) if kind == "G" else curl(G(item))
    assert not action(a, 4, tree) and not action(a, 4, loop)
    cy = [multiply(v, a) for v in xs] + [{}]
    for k, x in enumerate(xs):
        y = insertion(x, kind, item)
        d = plus(action(multiply(x, a), 4, loop), -1, multiply(action(x, 4, loop), a))
        assert not plus(d, 1, action(y, 4, tree)) and not action(y, 4, loop)
        add(cy[k + 1], 1, y)
    return cy


def check_tree(x):
    y = action(x, 4, tree)
    assert y
    ph = character(next(iter(y)))
    w = next(iter(y))
    letters = sum(w, ())
    wt = (
        sum(deg[i] for i, p, m in letters),
        (ph[1] + 2 * ph[2]) % 3,
        sum(p for i, p, m in letters),
        sum(m for i, p, m in letters),
    )
    rel = identities(wt, len(letters), 4, ph)
    assert not gain(echelon(list(map(integral, rel))), [y])


def check_pair(x, y, image):
    check_tree(x)
    assert plus(action(x, 4, loop), 1, action(y, 4, tree)) == image
    assert not action(y, 4, loop)
    assert not action(image, 4, tree) and not action(image, 4, loop)
    assert not rotate(x, True) and not rotate(y, True)


def short():
    for i, j in product(FLAVOURS, repeat=2):
        check_pair(
            L(i, j), lower_correction(i, j, "L"), scaled(32, multiply(scalar(i, j), S))
        )
        check_pair(
            H(i, j), lower_correction(i, j, "H"), scaled(-48, doublet_pair(i, j))
        )
        if i == j:
            check_pair(V(i), V1(i), scaled(16, multiply(S, G(i))))
    print("All ordered flavour choices for the scalar, doublet and mixed pairs passed.")


def full(xs, sign, identity):
    """Check every coefficient on words. The only variation allowed is identity."""
    for p, x in enumerate(xs):
        assert parity(x, sign) == x and not rotate(x, True)
        for w in x:
            slots = sorted((deg[i] for t in w for i, m, n in t), reverse=True)
            assert sum(slots[:3]) <= 5 and sum(slots[:4]) <= 8
        out = action(x, 4, tree)
        if p:
            add(out, 1, action(xs[p - 1], 4, loop))
        assert out == identity.get(p, {})
    assert not action(xs[-1], 4, loop)


def scalar_pairs(i, j):
    x = concrete([L(*i), lower_correction(*i, "L")], "scalar", j)
    y = concrete([L(*j), lower_correction(*j, "L")], "scalar", i)
    return [plus(a, -1, b) for a, b in zip(x, y, strict=True)]


def scalar_g(i, j):
    x = concrete([L(*i), lower_correction(*i, "L")], "G", j)
    y = concrete([V(j), V1(j)], "scalar", i)
    return [plus(a, -2, b) for a, b in zip(x, y, strict=True)]


def three_g(triple):
    x = [{}, {}, {}]
    for r in range(3):
        i, j, k = triple[r:] + triple[:r]
        v = concrete([H(i, j), lower_correction(i, j, "H")], "G", k)
        for a, b in zip(x, v, strict=True):
            add(a, 1, b)
    return x


def examples():
    for i, j in combinations(BILINEARS, 2):
        yield 14, (i, j), scalar_pairs(i, j)
    for i, j in product(BILINEARS, FLAVOURS):
        yield 15, (i, j), scalar_g(i, j)
    for t in combinations_with_replacement(FLAVOURS, 3):
        yield 15, t, three_g(t)


def first_examples():
    groups = {}
    for level, label, xs in examples():
        check_tree(xs[0])
        full(xs, 1 if level == 14 else -1, {0: action(xs[0], 4, tree)})
        key = level, character(next(iter(xs[0])))
        assert all(character(w) == key[1] for x in xs for w in x)
        groups.setdefault(key, {})[label] = xs[0]
    for level in (14, 15):
        count = sum(len(v) for k, v in groups.items() if k[0] == level)
        assert count == {14: 15, 15: 28}[level]
        print("Level", level, "explicit completions", count)
    return groups


def second():
    """Two choices of spectator at a fixed active X. Relabel for other flavours."""
    x = single
    y = spin_zero(plus(first_correction(4), Fraction(1, 3), curl(V(0))))
    z = spin_zero(plus(second_correction(4), Fraction(1, 3), curl(V1(0))))
    t = curl(multiply(S, G(0)))
    g = curl(G(0))
    assert plus(P, 1, t) == scaled(4, multiply(S, g))
    assert not action(x, 4, tree)
    a = scaled(Fraction(1, 3), curl(action(V(0), 4, tree)))
    assert plus(action(x, 4, loop), 1, action(y, 4, tree)) == a
    assert plus(action(y, 4, loop), 1, action(z, 4, tree)) == scaled(
        Fraction(64, 3), multiply(S, g)
    )
    assert not action(z, 4, loop)
    for key in [(1, 1), (1, 2)]:
        j = scalar(*key)
        low = L(*key, spectator=2 if key[0] == key[1] else 0)
        check_pair(low, lower_correction(*key, "L"), scaled(32, multiply(j, S)))
        k = concrete([low, lower_correction(*key, "L")], "curl", 0)
        assert not k[2] and bool(insertion(low, "curl", 0)) == (key == (1, 2))
        u = [multiply(v, j) for v in (x, y, z)]
        add(u[1], Fraction(-2, 3), k[0])
        add(u[2], Fraction(-2, 3), k[1])
        id1 = plus(multiply(a, j), Fraction(-2, 3), multiply(action(low, 4, tree), g))
        for i in FLAVOURS:
            full(
                [substitute(v, order(i)) for v in u], -1, {1: substitute(id1, order(i))}
            )
        print(
            "Second-page example",
            key,
            "terms",
            list(map(len, u)),
            "cross correction terms",
            len(insertion(low, "curl", 0)),
        )
