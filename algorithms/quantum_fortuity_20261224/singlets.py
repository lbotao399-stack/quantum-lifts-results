"""Complete spin and extension tests for the character of X at the sum of cubes."""

from fractions import Fraction
from functools import cache
from collections import Counter
from cayley import collect, curl
from fan import endpoint, path
from leigh import normal, derivative, matrix, space, trace_relations, multiply, deg
from fermat import (
    W,
    Y,
    P,
    W0,
    tree,
    loop,
    action,
    scaled,
    add,
    basis,
    identities,
    classical,
    character,
    combination,
    operators,
    universal,
)


def rotate(v, up):
    # Spin raising (or lowering) on divided jets. Simultaneous sum over letters.
    out = {}
    for w, c in v.items():
        for i, t in enumerate(w):
            for j, (k, p, m) in enumerate(t):
                if not (m if up else p):
                    continue
                r, s = (p + 1, m - 1) if up else (p - 1, m + 1)
                z = t[:j] + ((k, r, s),) + t[j + 1 :]
                u, sign = normal(w[:i] + (z,) + w[i + 1 :])
                if sign:
                    add(out, sign * c * (r if up else s), {u: 1})
    return out


def highest_half(v):
    correction = rotate(rotate(v, True), False)
    v = add(dict(v), Fraction(-1, 3), correction)
    assert not rotate(v, True)
    return v


def descendants():
    u, r = operators()
    cols = []
    for a in [(0, 1, -1), (4, 1, 1)]:
        z = {}
        for x, v, c in zip(a, u, r, strict=True):
            add(z, x, v)
            add(z, x, highest_half(c))
        d = add(derivative(z, 2), -1, derivative(rotate(z, False), 1))
        assert not rotate(d, True) and not rotate(d, False)
        cols.append(d)
    return cols


# Two explicit universally closed primitives.
current = collect([(1, "XYBL"), (-1, "XBYL")])
mixed = collect([(1, "XYBZC"), (-1, "XBYZC"), (-1, "XYBCZ"), (1, "XBYCZ")])
single = collect([(1, "XXAXA")])
probe = collect([(1, "XX AF")])


def direct(n):
    # The six consumed slots force a spectator X. The spin-zero tensor
    # of two second derivatives is unique. Nilpotence fixes the coefficient.
    assert not rotate(endpoint, True) and not rotate(endpoint, False)
    rows = basis(W[2], 4)
    rel = identities(W[2], 4, n)
    f = action(endpoint, n, tree)
    assert matrix(rows, rel + [f]).rank() == matrix(rows, rel).rank() + 1
    k = next(iter(f))
    nonzero = []
    for v in basis(W[0], 4):
        d = action(loop(v, n), n, loop)
        z = -Fraction(d.get(k, 0), f[k])
        assert d == scaled(-z, f)
        if z:
            nonzero.append(z)
        if v in probe:
            assert z == Fraction(20 * n, 3)
    assert Counter(nonzero) == (
        Counter({Fraction(20 * n, 3): 2})
        + Counter({Fraction(10 * n, 3): 6})
        + Counter({Fraction(n * n + 6, 3): 12})
        + Counter({Fraction(2 * (n * n + 6), 3): 3})
        + Counter({Fraction(n * n - 4, 3): 3})
    )
    assert probe.keys() <= set(basis(W[0], 4))


@cache
def factors(w, y, n):
    v = space(w, y)
    cols = [tree(u, n) for u in v] + trace_relations(w, y + 1, n)
    ker = universal(cols, space(w, y + 1))
    return [d for a in ker if (d := {v[i]: x for i, x in a.items() if i < len(v)})]


def products(w, length, n, phase=(1, 0, 0)):
    d, c, p, m = w
    cols = []
    for j in range(2, d - (length - 2) + 1) if p + m == 0 else range(d + 1):
        for h in range(3):
            for a in range(p + 1):
                for b in range(m + 1):
                    for x in factors((j, h, a, b), 2, n):
                        for y in factors(
                            (d - j, (c - h) % 3, p - a, m - b), length - 2, n
                        ):
                            u = {
                                k: r
                                for k, r in multiply(x, y).items()
                                if character(k) == phase
                            }
                            if u:
                                if length == 4:
                                    assert not action(x, n, loop) and not action(
                                        y, n, loop
                                    )
                                cols.append(u)
    return cols


def closed_factors(n):
    for v in [current, mixed]:
        assert not action(v, n, tree) and not action(v, n, loop)
    result = []
    for x, a in zip("XYZ", "ABC", strict=True):
        c = collect([(1, x + a + a)])
        r = combination([(n, a + "+L-"), (-n, a + "-L+")], check=False)
        assert not action(c, n, tree)
        assert not add(action(c, n, loop), 1, action(r, n, tree))
        assert not action(r, n, loop)
        result.append(multiply(collect([(1, "X" + x)]), c))
    assert action(collect([(1, "XAAA")]), n, tree) == collect(
        [(1, "XXAXA"), (2, "XXXAA"), (Fraction(-1, n), "XX XAA")]
    )
    if n == 3:
        rows = basis(W[0], 5)
        rel = identities(W[0], 5, n)
        residue = collect([(2, "XXXAA"), (-1, "XX XAA")])
        assert matrix(rows, rel + [residue]).rank() == matrix(rows, rel).rank()
    return result


def primitive_ranks(n):
    # A classical upper bound on the top row. No positive shift reaches it.
    v = basis(W[0], 5)
    inc = identities(W[0], 5, n) + [tree(u, n) for u in basis(W[0], 4)]
    cols = products(W[0], 5, n)
    known = closed_factors(n)
    r = matrix(v, inc).rank()
    assert r == {3: 71, 4: 38}.get(n, 32)
    gains = [
        matrix(v, inc + p).rank() - r
        for p in [
            cols,
            known,
            cols + known,
            cols + [single],
            cols + [mixed],
            cols + [mixed, single],
        ]
    ]
    assert gains == [3, 3, 3, 3 + (n > 3), 4, 4 + (n > 3)]
    sigma = []
    for w in (W0, W[1], (4, 0, 2, 0)):
        v = basis(w, 4)
        b = identities(w, 4, n) + [tree(u, n) for u in basis(w, 3)]
        prod = products(w, 4, n)
        r = matrix(v, b).rank()
        grow = matrix(v, b + prod).rank() - r
        if w == W0:
            translations = [derivative({u: 1}, 1) for u in basis((4, 0, 0, 0), 4)]
            assert matrix(v, b + prod + translations).rank() == r + grow
            assert matrix(v, b + prod + translations + [current]).rank() == r + grow + 1
        if w == W[1]:
            assert matrix(v, b + prod + [curl(current)]).rank() == r + grow + 1
        sigma.append(grow)
    assert sigma == ([2, 9, 6] if n == 3 else [5, 12, 9])
    print(
        n, "products at 11, middle magnetic ranks at 14", sigma, "undotted gains", gains
    )


def five():
    # Leading undotted operators. Interchange Y and Z with their duals.
    a = [
        (3, "XBB YY"),
        (-12, "XBYYB"),
        (-12, "XXABY"),
        (12, "XXAYB"),
        (3, "XX YAB"),
        (4, "XA XBY"),
        (3, "XX YBA"),
        (4, "XYB XA"),
        (-4, "XYB YB"),
        (4, "XBY YB"),
    ]
    b = [
        (1, "XYXBA"),
        (3, "XXXAA"),
        (1, "XAYXB"),
        (1, "XXABY"),
        (1, "XXBYA"),
        (-1, "XY XBA"),
        (-1, "XY XAB"),
        (1, "XYXAB"),
        (-1, "XYAXB"),
        (1, "XYA XB"),
        (-1, "XAY XB"),
    ]
    f = collect(
        [
            (1, "XBZYC"),
            (-1, "XYCBZ"),
            (1, "XZY BC"),
            (1, "XYZBC"),
            (-1, "XBC YZ"),
            (1, "XZB YC"),
            (1, "XBCYZ"),
            (-1, "XBZ YC"),
            (1, "XCBZY"),
            (-1, "XZBCY"),
            (1, "XBYCZ"),
            (1, "XCZYB"),
            (1, "XCYZB"),
            (-1, "XCB YZ"),
            (1, "XYBZC"),
            (1, "XZCBY"),
            (1, "XYC ZB"),
            (-1, "XYZ BC"),
            (1, "XZYCB"),
            (-1, "XCY ZB"),
        ]
    )
    table = str.maketrans("YBZC", "ZCYB")
    u = []
    for col in [a, b]:
        u.extend([collect(col), collect([(x, v.translate(table)) for x, v in col])])
    u.append(add(dict(f), -1, single))
    return u, f


def cancellation():
    # First test full classical extension. Then keep the leading operator
    # fixed and allow arbitrary choices of the two lower corrections.
    n = 4
    u, f = five()
    src = [basis(w, y) for w, y in zip(W, Y, strict=True)]
    out = [basis(w, y + 1) for w, y in zip(W, Y, strict=True)]
    rel = [identities(w, y + 1, n) for w, y in zip(W, Y, strict=True)]
    b = identities(W[0], 5, n) + [tree(v, n) for v in basis(W[0], 4)]
    ker = universal([tree(v, n) for v in src[0]], out[0])
    z = [{src[0][i]: x for i, x in c.items()} for c in ker]
    assert [matrix(src[0], b + t).rank() for t in [[], z, z + u, z + [f] + u]] == [
        38,
        44,
        49,
        49,
    ]
    assert all(
        len(x) == 5 and sorted(a for a, p, m in x) == [0, 1, 2, 4, 5]
        for v in f
        for x in [sum(v, ())]
    )
    for j in range(1, 4):
        rows = sum(out[:j], ())
        base = sum(rel[:j], [])
        for k in range(1, j):
            base += [tree(v, n) | (loop(v, n) if k + 1 < j else {}) for v in src[k]]

        def image(z):
            return action(z, n, tree) | (action(z, n, loop) if j > 1 else {})

        r = matrix(rows, base).rank()
        assert matrix(rows, base + list(map(image, u))).rank() == r
        assert matrix(rows, base + [image(f), image(single)]).rank() == r + int(j == 3)
        if j == 3:
            cf = add(image(f), Fraction(-16, 3), P)
            cs = add(image(single), Fraction(-16, 3), P)
            assert matrix(rows, base + [cf, cs]).rank() == r
            assert matrix(rows, base + [P]).rank() == r + 1
    print("Five primitive lifts. Two disjoint inputs first hit 16P/3 on page two.")


def full(n, mag, desc):
    w = [(a, c, p + mag, m - mag) for a, c, p, m in W[mag:]]
    y = Y[mag:]

    def row(i):
        return tuple(basis(t, j + i) for t, j in zip(w, y, strict=True))

    def rel(i):
        return [v for t, j in zip(w, y, strict=True) for v in identities(t, j + i, n)]

    inc, src, out = map(row, [-1, 0, 1])
    incoming, v, o = [sum(c, ()) for c in (inc, src, out)]
    bi, b, bo = map(rel, [-1, 0, 1])
    # The last two rows have at most four scalar slots. In the first
    # native row even the three largest letters have at most five.
    for t in v:
        assert sum(sorted((deg[i] for a in t for i, p, m in a), reverse=True)[:3]) <= 5
    d = {t: tree(t, n) | loop(t, n) for t in v}
    e = {}
    for t in incoming:
        z = tree(t, n) | loop(t, n)
        if not mag and t in inc[0]:
            z |= scaled(path(t, n, None, 1), endpoint)
        e[t] = z

    def apply(z, target):
        r = {}
        for t, x in z.items():
            add(r, x, target[t])
        return r

    assert all(not apply(column, d) for column in e.values())
    assert matrix(v, b).rank() == matrix(v, b + [apply(z, e) for z in bi]).rank()
    outid = matrix(o, bo).rank()
    assert matrix(o, bo + [apply(z, d) for z in b + desc]).rank() == outid
    base = b + list(e.values())
    rb = matrix(v, base).rank()
    assert rb == matrix(v, b + [tree(t, n) for t in incoming]).rank()
    pure = matrix(o, bo + [tree(t, n) for t in v]).rank()
    entire = matrix(o, bo + list(d.values())).rank()
    universal_rank = matrix(o, list(d.values())).rank()
    dims = [classical(t, j, n) for t, j in zip(w, y, strict=True)]
    counts = sum(dims), sum(dims) - entire + pure
    assert counts[0] == len(v) - rb - pure + outid
    assert counts[1] == len(v) - rb - entire + outid

    def image(extra=(), drop=()):
        # Dimension of (ker D + B + E)/B for universal D. Include
        # whole rows in B to project the leading term.
        before = base + [{t: 1} for t in drop]
        rest = matrix(o, [apply(z, d) for z in before + list(extra)]).rank()
        return len(v) - universal_rank - matrix(v, before).rank() + rest

    extension = image()
    augmented = image(desc)
    undotted = image(drop=sum(src[1:], ())) if not mag else 0
    print(
        n,
        "magnetic",
        mag,
        dims,
        "classical and final",
        counts,
        "universal",
        extension,
        "with descendants",
        augmented,
        "leading",
        undotted,
        "rank D",
        universal_rank,
    )
    expected = {3: ([5, 12, 1], [7, 1]), 4: ([12, 20, 1], [13, 1])}.get(
        n, ([6, 14, 1], [10, 1])
    )
    assert dims == expected[mag]
    assert entire - pure == ((5, 1) if n == 4 else (2, 0))[mag]
    assert (
        (extension, augmented, undotted) == ((8, 8, 0) if n == 3 else (11, 11, 0))
        if mag
        else (extension, augmented, undotted)
        == ((16, 16, 4) if n == 3 else (19, 19 + 2 * (n == 4), 4))
    )
    return counts, extension


def main():
    desc = descendants()
    cancellation()
    for n in range(3, 9):
        direct(n)
        primitive_ranks(n)
        if n > 6:
            continue
        z, u = full(n, 0, desc if n == 4 else [])
        m, v = full(n, 1, [])
        start, end = (a - b for a, b in zip(z, m, strict=True))
        states = (start, end + int(n >= 4), end, u - v)
        assert states == {3: (10, 8, 8, 8), 4: (19, 16, 15, 8)}.get(n, (10, 9, 8, 8))
        print(n, "singlets, pages one, two, final, extendible", states)


if __name__ == "__main__":
    main()
