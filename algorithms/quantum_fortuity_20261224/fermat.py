"""Leigh–Strassler with a sum of cubes. Exact state and product tests."""

from fractions import Fraction
from functools import cache

from cayley import collect, polarization
from leigh import matrix, split, space, derivative, trace_relations, multiply, normal
from triangle import one, anti
from couplings import add, P, T, W, Y


def character(word):
    # Independent cube roots of unity.
    c = [0, 0, 0]
    for tr in word:
        for i, _, _ in tr:
            if i < 6:
                c[i % 3] += 1 if i < 3 else -1
    return tuple(x % 3 for x in c)


def selected(word):
    return character(word) == (1, 0, 0)


@cache
def basis(w, y, phase=(1, 0, 0)):
    return tuple(v for v in space(w, y) if character(v) == phase)


@cache
def identities(w, y, n, phase=(1, 0, 0)):
    result = []
    for v in trace_relations(w, y, n):
        choice = {character(u) for u in v}
        assert len(choice) == 1
        if phase in choice:
            result.append(v)
    return result


@cache
def tree(v, n):
    return split(v, n, None, 1)


def loop(v, n):
    return one(v, n, None, 1)


def action(op, n, f):
    out = {}
    for v, r in op.items():
        add(out, r, f(v, n))
    return out


def scaled(k, v):
    return add({}, k, v)


def combination(rows, *, check=True):
    # Use a space between traces. Each plus or minus appends one divided dot.
    out = {}
    for c, s in rows:
        traces = []
        for tr in s.split():
            letters = []
            for z in tr:
                if z in "+-":
                    letters[-1][1 if z == "+" else 2] += 1
                else:
                    letters.append(["XYZABCFL".index(z), 0, 0])
            traces.append(tuple(map(tuple, letters)))
        w, sig = normal(tuple(traces))
        assert sig and (not check or selected(w))
        add(out, sig * c, {w: 1})
    return out


SG = combination([(1, "L-L+ XL+")])
W0 = (4, 0, 1, 0)
W1 = (1, 0, 2, 1)


def operators():
    vx = collect([(6, "XXAL"), (Fraction(-3, 2), "XX AL"), (-2, "XA XL")])
    vy = collect(
        [
            (6, "XYBL"),
            (-6, "XYLB"),
            (6, "XBLY"),
            (-6, "XLYB"),
            (-6, "XY BL"),
            (-6, "XB YL"),
            (2, "XL YB"),
        ]
    )
    vz = collect(
        [
            (6, "XZCL"),
            (-6, "XZLC"),
            (6, "XCLZ"),
            (-6, "XLZC"),
            (-6, "XZ CL"),
            (-6, "XC ZL"),
            (2, "XL ZC"),
        ]
    )
    cx = collect(
        [(1, "LXXXX"), (Fraction(-1, 2), "XX LXX"), (Fraction(-1, 3), "XXX LX")]
    )
    c = [cx, polarization("Y"), polarization("Z")]
    vx1 = combination([(48, "XL-L++"), (15, "XL+L+-"), (39, "XL+-L+")])
    vy1 = combination([(12, "XL+-L+"), (12, "XL+L+-")])
    v = [vx, vy, vz]
    for f, g, u, k in zip(v, c, [vx1, vy1, vy1], [-8, 16, 16], strict=True):
        assert action(f, 4, tree) == scaled(6, g)
        assert add(action(f, 4, loop), 1, action(u, 4, tree)) == scaled(k, SG)
        assert not action(u, 4, loop)
    words = basis(W0, 5)
    rel = identities(W0, 5, 4)
    assert matrix(words, rel + c).rank() == matrix(words, rel).rank() == 3
    base = [tree(w, 4) for w in basis(W0, 4)]
    assert matrix(words, base + c).rank() == matrix(words, base).rank() == 19
    assert matrix(words, c).rank() == 3
    assert matrix(words, base + rel).rank() == 19
    assert not action(SG, 4, tree) and not action(SG, 4, loop)
    print("Three independent identities at 11. First coefficients -8,16,16")
    return v, [vx1, vy1, vy1]


def universal(cols, words):
    # Nullspace vectors index columns. Do not clear a different denominator in
    # each column when a relation among the input vectors is required.
    from math import lcm

    den = lcm(*(x.denominator for c in cols for x in c.values()))
    from flint import fmpz_mat

    ind = {u: i for i, u in enumerate(words)}
    a = fmpz_mat(len(words), len(cols))
    for i, c in enumerate(cols):
        for u, x in c.items():
            a[ind[u], i] = int(den * x)
    m, r = a.nullspace()
    assert r == len(cols) - a.rank()
    return [{i: int(m[i, j]) for i in range(len(cols)) if m[i, j]} for j in range(r)]


def classical(w, y, n):
    v = basis(w, y)
    inc = identities(w, y, n) + [tree(t, n) for t in basis(w, y - 1)]
    rel = identities(w, y + 1, n)
    out = basis(w, y + 1)
    return (
        len(v)
        - matrix(v, inc).rank()
        - matrix(out, rel + [tree(t, n) for t in v]).rank()
        + matrix(out, rel).rank()
    )


def level11(n, extra):
    v = basis(W0, 4)
    g = basis(W0, 5)
    incoming = identities(W0, 4, n) + [tree(t, n) for t in basis(W0, 3)]
    top = [tree(t, n) for t in v]
    k = universal(top, g)
    ker = [{v[i]: x for i, x in col.items()} for col in k]
    base = matrix(v, incoming).rank()
    stable = matrix(v, incoming + ker).rank() - base
    assert matrix(v, incoming + ker + extra).rank() - base == stable + (
        3 if n == 4 else 0
    )
    assert classical(W1, 4, n) == 1 and classical((1, 0, 3, 0), 4, n) == 0
    assert classical(W1, 3, n) == 1 and classical((1, 0, 3, 0), 3, n) == 0
    ranks = []
    for y, probe in [(4, SG), (3, derivative(combination([(1, "XL-L+")]), 1))]:
        rows = basis(W0, y + 1) + basis(W1, y)
        fixed = (
            identities(W0, y + 1, n)
            + identities(W1, y, n)
            + [tree(t, n) for t in basis(W1, y - 1)]
        )
        src = basis(W0, y)
        cols = [tree(t, n) | loop(t, n) for t in src]
        r0 = matrix(rows, fixed + [tree(t, n) for t in src]).rank()
        r = matrix(rows, fixed + cols).rank()
        rp = matrix(rows, fixed + cols + [probe]).rank()
        assert (r - r0, rp - r) == ((1, 0) if n == 4 and y == 4 else (0, 1))
        ranks.append((r0, r, rp))
    u = classical(W0, 4, n)
    assert (u, stable) == {3: (3, 3), 4: (9, 6)}.get(n, (6, 6))
    print(n, "level 11 classes and universal", u, stable, "two blocks", *ranks)


def first_correction(n):
    return combination(
        [
            (-2, "XX- AL+"),
            (2, "XX+ AL-"),
            (n, "AAL-L+"),
            (-n, "AAL+L-"),
            (Fraction(4, 3), "XA- XL+"),
            (Fraction(-4, 3), "XA+ XL-"),
            (Fraction(-2, 3), "XL- X+A"),
            (Fraction(2, 3), "XL+ X-A"),
            (1, "XX A-L+"),
            (-1, "XX A+L-"),
        ]
    )


def second_correction(n):
    result = []
    for x, words in [
        (n * n - Fraction(44, 9), ["XL--L++", "XL++L--"]),
        (n * n - 8, ["X+L+L--", "X+L--L+", "X-L++L-", "X-L-L++"]),
        (Fraction(-14, 9), ["XL+-L+-"]),
    ]:
        result.extend((x, w) for w in words)
    return combination(result)


def leading(n):
    v = collect([(1, "XXAXA")])
    c = first_correction(n)
    assert not action(v, n, tree)
    assert not add(action(v, n, loop), 1, action(c, n, tree))
    r = add(action(c, n, loop), Fraction(-4 * n, 3), P)
    assert not add(dict(r), 1, action(second_correction(n), n, tree))
    target = basis(W[2], 4)
    b = [tree(u, n) for u in basis(W[2], 3)]
    assert matrix(target, b + [r]).rank() == matrix(target, b).rank() == 12
    return v


def level14(n):
    src = [basis(w, y) for w, y in zip(W, Y, strict=True)]
    out = [basis(w, y + 1) for w, y in zip(W, Y, strict=True)]
    rel = [identities(w, y + 1, n) for w, y in zip(W, Y, strict=True)]

    def block(i, j):
        rows = sum(out[i:j], ())
        cols = (
            sum(rel[i:j], [])
            + [tree(v, n) | loop(v, n) for v in sum(src[i : j - 1], ())]
            + [tree(v, n) for v in src[j - 1]]
        )
        r = matrix(rows, cols).rank()
        if i == j - 1 or j < 3:
            return r
        return r, tuple(matrix(rows, cols + u).rank() - r for u in ([P], [T], [P, T]))

    a, b, c = [block(i, i + 1) for i in range(3)]
    left = block(0, 2)
    r, early = block(1, 3)
    full, late = block(0, 3)
    ranks = (a, b, c, left, r, full)
    print(n, "level 14", ranks, early, late, "second", full - left - r + b)
    assert ranks == {
        3: (186, 218, 13, 405, 232, 419),
        4: (130, 174, 12, 306, 188, 321),
        5: (116, 164, 12, 281, 176, 294),
    }.get(n, (107, 164, 12, 272, 176, 285))
    assert early == {3: (0, 1, 1), 4: (1, 0, 1)}.get(n, (1, 1, 2))
    assert late == ((0, 0, 0) if n == 4 else (0, 1, 1))
    assert full - left - r + b == int(n >= 4)
    assert classical(W[2], 4, n) - classical((1, 0, 3, 1), 4, n) == 2


def colour_split():
    def entry(u, n, f):
        return {w: x * Fraction(n ** len(w), n ** len(u)) for w, x in f(u, n).items()}

    def pieces(u):
        v = entry(u, 1, loop)
        w = entry(u, 2, loop)
        r = add(scaled(Fraction(2, 3), w), Fraction(-1, 3), v)
        s = add(dict(v), -1, r)
        for n in (4, 5, 6):
            assert entry(u, n, tree) == entry(u, 1, tree)
            assert entry(u, n, loop) == add(scaled(n, r), Fraction(1, n), s)
        return r, s

    for k in range(3):
        src = basis(W[k], Y[k])
        for v in src:
            assert not anti(v, 5, None, 1)
            assert all(selected(y) for y in tree(v, 5) | loop(v, 5))
        if k == 2:
            continue
        r, s = map(list, zip(*(pieces(v) for v in src)))
        rows = basis(W[k], Y[k] + 1) + basis(W[k + 1], Y[k + 1] + 1)
        other = [entry(v, 1, tree) for v in basis(W[k + 1], Y[k + 1])]
        x = [entry(v, 1, tree) for v in src]

        def rank(a):
            return matrix(
                rows, other + [u | v for u, v in zip(x, a, strict=True)]
            ).rank()

        res = matrix(rows, other + x).rank(), rank(r), rank(s)
        print("Universal adjacent ranks, diagonal N and 1/N", k, res)
        assert res == [(271, 272, 271), (176, 176, 176)][k]


def main():
    assert SG == multiply(collect([(1, "XL")]), {(((7, 0, 1), (7, 1, 0)),): 1})
    op, _ = operators()
    for n in range(3, 9):
        if n <= 6:
            level11(n, op if n == 4 else [])
        leading(n)
        level14(n)
    colour_split()


if __name__ == "__main__":
    main()
