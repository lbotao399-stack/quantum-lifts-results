"""Possible lower factors at fixed level, spins and the nonanomalous flavour symmetry."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product

from low import counts, cycles, inputs, project, relations

from fermat import tree
from leigh import space, trace_relations
from partners18 import flavour_sum
from short_pairs import gain, parity
from traces18 import echelon, integral
from twined import centralizer, colour, partitions, polynomial


def rows(j, spin):
    # spin and the magnetic difference are twice their physical values.
    for dot in range(spin, j // 3 + 1, 2):
        if (j - 3 * dot) % 2:
            continue
        d = (j - 3 * dot) // 2
        m = (dot - spin) // 2
        for y in range(2, d + dot + 1):
            yield d, m + spin, m, y, d + dot - y


def all_rows(j, c, h):
    return {
        (t, spin): n
        for spin in range(j // 3 + 1)
        for t, n in counts(j, c, h, spin).items()
    }


def channels():
    # For levels not divisible by three all D charges are cyclic translates
    # of the neutral charge. Only equal exchange signs can give a singlet.
    out = []
    for j in (4, 5, 7, 8):
        for c, h in product((-1, 1), repeat=2):
            a = all_rows(j, c, h)
            b = all_rows(18 - j, -c, h)
            for (t, spin), k in a.items():
                if (2 - t, spin) in b:
                    out.append((j, t, spin, c, h, k, b[2 - t, spin]))
    assert out == [
        (4, 0, 0, 1, 1, 2, 14),
        (5, 0, 1, -1, 1, 1, 8),
        (7, 1, 1, 1, 1, 2, 2),
        (8, 1, 0, -1, -1, 1, 3),
        (8, 1, 0, -1, 1, 1, 5),
        (8, 0, 0, 1, 1, 9, 1),
    ]
    print("Raw noncentral-level pairs", out)


@cache
def signed(j, c, h, spin, n, charged=False):
    # D-neutral charge and reflection h, or D eigenvalue omega without reflection.
    z = Fraction(0)
    for y in range(2, j // 2 + 1):
        for cyc in partitions(y):
            for trans in (0, 1):
                coefficient = Fraction(
                    c**trans * colour(cyc, n, trans),
                    (2 if charged else 4) * centralizer(cyc),
                )
                for swap in range(1 if charged else 2):
                    for (lev, p, m, ph), k in polynomial(cyc, trans, swap).items():
                        if lev != j or p - m not in (spin, spin + 2):
                            continue
                        if swap or (ph[1] - ph[2]) % 3 == int(charged):
                            z += (
                                coefficient * h**swap * k * (1 if p - m == spin else -1)
                            )
    assert z.denominator == 1
    return int(z)


@cache
def dimensions(d, p, m, y, c, h, finite, charged):
    if m < 0:
        return 0
    if charged:

        def proj(v):
            return integral(parity(v, c))

        def letters(y):
            return space((d, 1, p, m), y) if y >= 2 else ()

        def ids(y):
            return (
                [proj(v) for v in trace_relations((d, 1, p, m), y, 4)] if finite else []
            )
    else:

        def proj(v):
            return integral(project(v, c, h))

        def letters(y):
            return inputs(d, p, m, y, c, h)

        def ids(y):
            return relations(d, p, m, y, c, h) if finite else []

    den = echelon(ids(y) + [proj(tree(w, 4)) for w in letters(y - 1)])
    split = echelon(ids(y + 1))
    out = gain(den, [proj({w: 1}) for w in letters(y)]) - gain(
        split, [proj(tree(w, 4)) for w in letters(y)]
    )
    assert out >= 0
    if finite and not charged:
        assert out == len(cycles(d, p, m, y, c, h))
    return out


def spectrum(j, c, h, spin, finite, charged=False):
    u = Counter()
    for d, p, m, y, t in rows(j, spin):
        a = dimensions(d, p, m, y, c, h, finite, charged)
        b = dimensions(d, p + 1, m - 1, y, c, h, finite, charged)
        assert a >= b
        if a > b:
            u[t] += a - b
    assert sum((-1) ** (t + spin) * k for t, k in u.items()) == signed(
        j, c, h, spin, 4 if finite else 9, charged
    )
    return dict(sorted(u.items()))


def permutation_singlets(j, c, h, spin):
    """D neutral and cyclically invariant with exchange h at four colours."""

    def red(v):
        return integral(project(flavour_sum(v, h), c, h))

    @cache
    def r(d, p, m, y):
        if m < 0:
            return 0
        # These are coinvariants. Sum over the cyclic group after restricting
        # to the exchange eigenspace, using its full symmetrizer in red().
        base = echelon(
            relations(d, p, m, y, c, h)
            + [
                integral(project(tree(w, 4), c, h))
                for w in inputs(d, p, m, y - 1, c, h)
            ]
        )
        return gain(base, [red(v) for v in cycles(d, p, m, y, c, h)])

    out = Counter()
    for d, p, m, y, t in rows(j, spin):
        a, b = r(d, p, m, y), r(d, p + 1, m - 1, y)
        assert a >= b
        if a > b:
            out[t] += a - b
    return dict(sorted(out.items()))


def central():
    # At j=6 no charged factors, and at j=9 none at positive left spin.
    for j in (6, 9):
        for c in (-1, 1):
            for spin in range(j // 3 + 1):
                u = spectrum(j, c, 1, spin, True, True)
                assert not u or (j == 9 and set(u) == {0})
    pairs = []
    for j in (6, 9):
        for c, h in product((-1, 1), repeat=2):
            if j == 9 and c == 1:
                continue
            a = all_rows(j, c, h)
            b = all_rows(18 - j, -c, h)
            for (t, spin), k in a.items():
                if (2 - t, spin) in b:
                    pairs.append((j, t, spin, c, h, k, b[2 - t, spin]))
    assert pairs == [(6, 0, 0, -1, -1, 1, 3), (9, 0, 1, -1, 1, 5, 1)]
    print("Raw pairs at levels divisible by three", pairs)
    for args, expected in [
        ((6, -1, -1, 0), {0: 1}),
        ((6, 1, 1, 0), {0: 2}),
        ((9, -1, 1, 1), {0: 3}),
        ((9, 1, 1, 1), {1: 2, 2: 1}),
        ((9, 1, -1, 1), {0: 1}),
        ((12, 1, -1, 0), {1: 1, 2: 2}),
    ]:
        assert permutation_singlets(*args) == expected
        print("Cyclic invariants", args, expected)


def protected():
    for args, x, y in [
        ((4, 1, 1, 0), {0: 2}, {0: 2}),
        ((5, -1, 1, 1), {0: 1}, {0: 1}),
        ((6, -1, -1, 0), {0: 1}, {0: 1}),
        ((7, -1, 1, 1), {0: 1}, {0: 1}),
        ((7, 1, 1, 1), {1: 2}, {1: 2}),
        ((8, -1, -1, 0), {1: 1}, {1: 1}),
        ((8, 1, 1, 0), {0: 9}, {0: 9}),
        ((9, -1, 1, 1), {0: 5}, {0: 5}),
        ((9, 1, 1, 1), {1: 2, 2: 1}, {1: 2, 2: 1}),
        ((9, 1, -1, 1), {0: 1}, {0: 1}),
        ((10, 1, -1, 0), {1: 1}, {1: 3}),
        ((10, -1, 1, 0), {1: 1, 2: 1}, {1: 1, 2: 1}),
        ((12, 1, -1, 0), {0: 15, 1: 2, 2: 1}, {0: 14, 1: 4, 2: 3}),
        ((14, -1, 1, 0), {0: 3, 1: 14, 2: 7}, {0: 3, 1: 12, 2: 14}),
    ]:
        assert [spectrum(*args, n) for n in (False, True)] == [x, y]
        print("Inputs", args, x, y)
    for finite, n in [(False, 21), (True, 24)]:
        assert spectrum(12, -1, 1, 0, finite, True) == {1: n}
        print("Charged j12", finite, n, "fermions")


def universal_channels():
    # Check the higher-colour channels before identities independently.
    def raw(j, c, h):
        return {
            (t, spin): k
            for spin in range(j // 3 + 1)
            for t, k in spectrum(j, c, h, spin, False).items()
        }

    for j in (6, 9):
        for c in (-1, 1):
            for spin in range(j // 3 + 1):
                z = spectrum(j, c, 1, spin, False, True)
                assert not z or (j == 9 and set(z) == {0})
    pairs = []
    for j in range(4, 10):
        for c, h in product((-1, 1), repeat=2):
            if j == 9 and c == 1:
                continue
            for (t, spin), k in raw(j, c, h).items():
                if t > 2:
                    continue
                n = spectrum(18 - j, -c, h, spin, False).get(2 - t, 0)
                if n:
                    pairs.append((j, t, spin, c, h, k, n))
    assert pairs == [
        (4, 0, 0, 1, 1, 2, 7),
        (5, 0, 1, -1, 1, 1, 4),
        (6, 0, 0, -1, -1, 1, 1),
        (8, 1, 0, -1, -1, 1, 1),
        (8, 1, 0, -1, 1, 1, 1),
        (8, 0, 0, 1, 1, 9, 1),
        (9, 0, 1, -1, 1, 5, 1),
    ]
    print("Raw pairs before identities", pairs)


def run():
    universal_channels()
    channels()
    central()
    protected()
