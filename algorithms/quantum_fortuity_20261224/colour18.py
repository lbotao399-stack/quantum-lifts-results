"""All colour dimensions from four up for the 21 level-18 pairings."""

from collections import Counter
from fractions import Fraction

from birth import cyclic
from census import clear
from fermat import action, basis, tree
from leigh import pattern, fold
from ordered18 import apply, matrices, opposite, spaces, stacked
from partners18 import sources
from couplings import add
from cayley import collect
from traces18 import WIDTH, echelon, eliminate, integral, modulo, rank, shift
from twined import PHASES, signed


def identities(t):
    """The seven-letter row at N=5,6. At most one colour path is fixed."""
    a, b = {}, {}
    expected = [t.n - abs(signed(n, t.sign)[7, t.weight[2], t.ph]) for n in (5, 6)]
    for k in sorted({tuple(sorted(sum(v, ()))) for v in t.v}):
        fixed = {}
        total = Counter()
        for perm, cycles in pattern(7):
            w, x = fold(cycles, k)
            if not x:
                continue
            total[w] += x
            for i, j in enumerate(perm):
                fixed.setdefault((i, j), Counter())[w] += x
        eliminate(b, integral(t.proj(total)))
        for v in fixed.values():
            eliminate(a, integral(t.proj(v)))
        if [len(a), len(b)] == expected:
            break
    assert [len(a), len(b)] == expected
    return [[v for _, v, _ in p.values()] for p in (a, b)]


def weighted(rows, n):
    m = matrices(rows, n)
    result = []
    for p, block in enumerate(m):
        sector = []
        for i, col in enumerate(block):
            k = len(rows[p][0].v[i])
            sector.append(
                tuple(
                    {
                        j: Fraction(n, 4) ** (len(rows[p + r][1].v[j]) - k - r) * c
                        for j, c in b.items()
                    }
                    for r, b in enumerate(col)
                )
            )
        result.append(sector)
    return result


def universal(rows, m, inputs, targets):
    """The first image is constant and the second classes have constant representatives."""
    u, v = rows[0][0], rows[2][1]
    _, kernel, split = stacked(rows, m, 1, 1, carry="all")
    first = [{j % WIDTH: c for j, c in x.items()} for x in kernel]
    base = echelon(v.spin + [integral(a) for a, b in m[2]])
    q4 = [apply(m[1], x, 1) for x in first]
    image = base.copy()
    for col in q4:
        eliminate(image, integral(col))
    assert rank(modulo(image, [integral(z) for z in targets])) == len(inputs)
    for n in (4, 5, 8):
        b = m if n == 4 else weighted(rows, n)
        assert all(
            x[0] == y[0]
            for p, t in zip(m, b, strict=True)
            for x, y in zip(p, t, strict=True)
        )
        # Equality of the two affine first maps at 4 and 8 suffices.
        if n == 8:
            for x, y in zip(first, q4, strict=True):
                assert not modulo(base, [integral(add(apply(b[1], x, 1), -1, y))])
        for x, z in zip(inputs, targets, strict=True):
            a = u.proj(x)
            assert not apply(b[0], a, 0)
            w = opposite(split, shift(apply(b[0], a, 1), 1))
            correction = {i % WIDTH: c for i, c in w.items()}
            residual = add(apply(b[1], correction, 1), -1, z)
            assert not modulo(image, [integral(residual)])
    return len(image) - len(base)


def gain(pivots, rel, p, cols):
    more = pivots.copy()
    for col in rel:
        eliminate(more, shift(col, p))
    return rank(modulo(more, cols))


def one(s, ph):
    rows = spaces(s, ph, 7)
    u, t, v = rows[0][0], rows[1][1], rows[2][1]
    pairs = list(sources(u))
    xs = [a for a, b in pairs]
    z = [v.proj(b) for a, b in pairs]
    m = matrices(rows)
    d1 = universal(rows, m, xs, z)
    # Four colours. Allow identities in just one of the two equations.
    piv = stacked(rows, m, 1, 2)[2]
    cols = [integral(shift(x, 2)) for x in z]
    middle = gain(piv, t.rel, 1, cols)
    late = gain(piv, v.rel, 2, cols)
    assert middle == 0 and late == len(xs) - int(ph == PHASES[0])
    if ph == PHASES[0]:
        trace = {}
        for col in cols:
            add(trace, 1, col)
        assert gain(piv, v.rel, 2, [trace]) == 0
    ranks = []
    for n, relations in zip((5, 6), identities(t), strict=True):
        # Use the original, unweighted coordinates for the identity columns.
        assert v.n == abs(signed(n, s)[6, 2, ph])
        mat = matrices(rows, n)
        y = [integral(shift(apply(mat[0], u.proj(a), 1), 1)) for a in xs]
        assert not modulo(stacked(rows, mat, 1, 1)[2], y)
        piv = stacked(rows, mat, 1, 2)[2]
        ranks.append(gain(piv, relations, 1, y))
    assert ranks == [0 if ph == PHASES[0] else len(xs), len(xs)]
    print(
        "C",
        s,
        ph,
        "first image",
        d1,
        "second all universal",
        len(xs),
        "four, middle only then last only",
        middle,
        late,
        "at five and six",
        ranks,
        flush=True,
    )
    if ph == PHASES[0]:
        square_classes(u)
    clear()
    return d1, len(xs), late, *ranks


def square_classes(u):
    """Check the degree-five characteristic polynomial and the nonzero replacement."""
    x = collect([(1, "XX XXAXA")])
    w = collect([(1, "XX XX XAA")])
    identity = collect(
        [
            (-3, "XX XX XAA"),
            (12, "XX XXXAA"),
            (8, "XXX XXAA"),
            (6, "XXXX XAA"),
            (-24, "XXXXXAA"),
        ]
    )
    for n in (4, 5, 6):
        k = collect(
            [
                (6 - Fraction(8, n), "XX XAAA"),
                (-8, "XXXAAA"),
                (-8, "XXAXAA"),
                (Fraction(8, 3), "XAXAXA"),
                (Fraction(8, 3), "XXX AAA"),
                (6, "XXA XAA"),
            ]
        )
        a = 6 - Fraction(16, n)
        b = 3 - Fraction(12, n) + Fraction(8, n * n)
        assert action(k, n, tree) == add(add(dict(identity), a, x), b, w)
    for n, rel in zip((4, 5, 6), [u.rel, *identities(u)], strict=True):
        zero = echelon(
            rel + [integral(u.proj(tree(k, n))) for k in basis(u.weight, 6, u.ph)]
        )
        a = [integral(u.proj(c)) for c in cyclic(x)]
        b = [integral(u.proj(c)) for c in cyclic(w)]
        assert rank(modulo(zero, a)) == rank(modulo(zero, b)) == 3
        assert rank(modulo(zero, a + b)) == (3 if n < 6 else 6)
        if n < 6:
            assert not modulo(echelon(rel), [integral(u.proj(identity))])
            f = Fraction(1, 4) if n == 4 else Fraction(23, 70)
            assert not modulo(
                zero, [integral(add(c, f, d)) for c, d in zip(a, b, strict=True)]
            )
    print("Square replacement at four and five -1/4, -23/70. Joint ranks 3, 3, 6.")


def main():
    total = [0] * 5
    for s, ph, mult in [
        (-1, PHASES[0], 1),
        (-1, PHASES[1], 1),
        (-1, PHASES[3], 6),
        (1, PHASES[1], 1),
    ]:
        total = [x + mult * y for x, y in zip(total, one(s, ph), strict=True)]
    assert total == [31, 21, 20, 18, 21]
    print("First, universal second, four with last identities, five, six", total)


if __name__ == "__main__":
    main()
