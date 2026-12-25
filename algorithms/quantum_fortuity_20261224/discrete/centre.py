"""Central and opposite phase gaugings of the sum-of-cubes theory at level 18."""

from collections import Counter
from itertools import product, permutations
from birth import cyclic, substitute
from cayley import collect
from census import clear
from composites.classify import add_columns, projected, project
from fermat import basis, tree
from couplings import add
from leigh import multiply
from ordered18 import apply, matrices, spaces, stacked
from partners18 import single_trace, middle_square, sources
from primary18 import derivative_columns
from products18 import phases, closed
from short_pairs import gain
from singlets import single
from traces18 import echelon, eliminate, integral, rank
from twined import PHASES


def invariant(row, p, depth, group, finite=True):
    """All products of separately invariant factors, before the derivative quotient."""
    slots = 9 - 3 * p
    length = 7 - p
    for a in range(2, length // 2 + 1):
        for c, g, h in product(range(slots + 1), range(p + 1), range(p + 1)):
            if c + g + h < a or slots - c + 2 * p - g - h < length - a:
                continue
            for f in phases(c):
                z = tuple((t - x) % 3 for t, x in zip(row.ph, f, strict=True))
                if group == "centre":
                    if c % 3:
                        continue
                    assert sum(f) % 3 == sum(z) % 3 == 0
                elif group == "opposite":
                    if f[0] != f[1]:
                        continue
                    assert z[0] == z[1]
                else:
                    raise ValueError(group)
                left = closed(c, g, h, a, f, finite, depth)
                if not left:
                    continue
                right = closed(slots - c, p - g, p - h, length - a, z, finite, depth)
                for v in left:
                    for b in right:
                        r = integral(row.proj(multiply(v, b)))
                        if r:
                            yield r


def correction(rows, m, group):
    w = rows[1][0]
    v = rows[2][1]
    den = echelon(v.constraints(True) + [integral(a) for a, _ in m[2]])

    def image(vs):
        return [integral(apply(m[1], x, 1)) for x in vs]

    def first(finite):
        return image(
            project(y, 1) for y in stacked(rows, m, 1, 1, finite, carry="all")[1]
        )

    u = first(False)
    f = first(True)
    d = image(derivative_columns(w, 7, 1, True, 0))
    b = image(invariant(w, 1, 0, group))
    h = derivative_columns(v, 8, 2, False, 0)
    pairs = list(sources(rows[0][0]))
    z = [integral(v.proj(x)) for _, x in pairs]
    base = add_columns(den, u, d, b)
    assert not gain(add_columns(den, f), z + u + d + b)
    assert not gain(base, h)
    # The nine ancestors with overlapping flavour are the three powers
    # and the first dressing at each permutation of 120, in sources() order.
    ambiguous = []
    if w.ph == (0, 0, 0):
        ambiguous = z
    if w.ph == (1, 2, 0) and w.sign == -1:
        assert len(pairs) == 2 and pairs[1][0] == new_sources(rows[0][0])[0]
        ambiguous = z[:1]
    before = gain(base, ambiguous)
    after = gain(add_columns(base, ambiguous), z)
    assert before + after == gain(base, z)
    if group == "centre":
        assert after == len(pairs) - len(ambiguous)
        assert before == len(ambiguous) - int(len(ambiguous) == 3)
    if group == "centre" and w.sign < 0 and w.ph == (0, 0, 0):
        # Sources are the three cyclic powers O_X Tr(X^2). Keep a common
        # coefficient when adding them, before clearing denominators.
        total = Counter()
        for _, x in sources(rows[0][0]):
            total.update(v.proj(x))
        assert not gain(base, [integral(total)])
    return tuple(gain(den, x) for x in (u, f, b, u + d + b)) + (
        gain(base, z),
        before,
        after,
    )


def new_sources(row):
    if row.ph == (1, 2, 0):
        return [multiply(single, collect([(1, "YY")]))] if row.sign < 0 else []
    if row.ph != (1, 1, 1):
        return []
    if row.sign > 0:
        return [single_trace(1)]
    return cyclic(multiply(single, collect([(1, "YZ")]))) + [
        single_trace(-1),
        middle_square(),
    ]


def measure(rows, m, p, group):
    w = rows[p][0]
    ext = projected(rows, m, p, 3, lower=bool(p))
    z = projected(rows, m, p, 3, True)
    den = echelon(w.constraints(True) + ext)
    if p:
        den = add_columns(den, derivative_columns(w, 7, p, True, 2))
    n = gain(den, z)
    if not n:
        return (0, 0, 0, 0, 0)
    pr = [list(invariant(w, p, h, group)) for h in range(3)]
    base = add_columns(den, pr[2])
    assert len(base) - len(den) + gain(base, z) == n
    full = base.copy()
    size = 0
    for c in z:
        if eliminate(full, c, {size: 1}) is None:
            size += 1

    def inter(cols):
        piv = full.copy()
        vals = [r for x in cols if (r := eliminate(piv, x))]
        assert rank(vals) == size - gain(add_columns(base, cols), z)
        return vals

    early = inter(pr[0])
    first = inter(projected(rows, m, p, p + 1))
    assert rank(early) >= rank(inter(pr[1]))
    if group == "centre":
        assert not early
        ok = add_columns(base, pr[0])
        if p:
            ok = add_columns(ok, derivative_columns(w, 7, p, True, 0))
        assert gain(ok, z) == size
    if not p:
        v = new_sources(w)
        test = [integral(w.proj(x)) for x in v]
        assert not gain(full, test)
        assert gain(base, test) == len(test) == rank(first)
        if test:
            assert not gain(add_columns(den, projected(rows, m, 0, 1)), test)
            plus = add_columns(base, pr[0])
            on_class = add_columns(
                echelon(
                    w.constraints(True)
                    + [integral(w.proj(tree(k, 4))) for k in basis(w.weight, 6, w.ph)]
                ),
                pr[0],
            )
            # The same test on universal tree cycles precedes any identities.
            up = add_columns(
                echelon(
                    [integral(w.proj(tree(k, 4))) for k in basis(w.weight, 6, w.ph)]
                ),
                invariant(w, 0, 0, group, False),
            )
            expect = [1] * len(test)
            if group == "opposite" and len(test) == 5:
                expect[2] = 0
            for b in (plus, on_class, up):
                assert gain(b, test) == sum(expect)
                assert [gain(b, [a]) for a in test] == expect
            if w.ph == (1, 1, 1):

                def swapped(x):
                    return substitute(x, (1, 0, 2))

                even = []
                for x in v:
                    even.append(integral(w.proj(add(x.copy(), 1, swapped(x)))))
                assert gain(base, even) == (4 if w.sign < 0 else 0)
    return (n, size, rank(early), rank(inter(pr[1])), rank(first))


def lower():
    # Independent bound on the two surviving proper products. At three slots
    # only lengths two and three are possible on the undotted row.
    results = []
    for d, y in ((3, 2), (3, 3), (6, 4)):
        totals = []
        for f in phases(d):
            key = (d, (f[1] + 2 * f[2]) % 3, 0, 0)
            base = echelon([integral(tree(v, 4)) for v in basis(key, y - 1, f)])
            dims = [gain(base, closed(d, 0, 0, y, f, fin)) for fin in (False, True)]
            if any(dims):
                totals.append((f, *dims))
        results.append(totals)
    print("Central lower factors before and after identities", results)
    assert results == [[], [((1, 1, 1), 2, 2)], [((0, 0, 0), 1, 2)]]


def even_sources():
    mixed = cyclic(multiply(single, collect([(1, "YZ")])))
    seed = multiply(single, collect([(1, "YY")]))
    different = [substitute(seed, g) for g in permutations(range(3))]
    groups = [different, mixed, [single_trace(-1), middle_square()], [single_trace(1)]]
    dims = []
    for vs in groups:
        assert rank(vs) == len(vs)
        fixed = [add(x.copy(), 1, substitute(x, (1, 0, 2))) for x in vs]
        assert rank(vs + fixed) == len(vs)
        dims.append(rank(fixed))
    assert dims == [3, 2, 2, 0]
    print("Exchange-even second losses", dims, "total", sum(dims))


def run():
    lower()
    even_sources()
    totals = {"centre": [0] * 12, "opposite": [0] * 12}
    rows = {label: [[0] * 5, [0] * 5] for label in totals}
    for i in (3, 1, 0, 2):
        for s in (-1, 1):
            r = spaces(s, PHASES[i], 7)
            m = matrices(r)
            for group in totals:
                if group == "opposite" and i == 3:
                    continue
                x = correction(r, m, group)
                a = measure(r, m, 0, group)
                b = measure(r, m, 1, group)
                z = tuple(u + v for u, v in zip(a, b, strict=True))
                mult = 6 if i == 3 else 1
                for p, line in enumerate((a, b)):
                    for j, c in enumerate(line):
                        rows[group][p][j] += mult * c
                totals[group] = [
                    t + mult * u for t, u in zip(totals[group], z + x, strict=True)
                ]
                print(
                    group,
                    "phase",
                    PHASES[i],
                    "C",
                    s,
                    "undotted",
                    a,
                    "next",
                    b,
                    "correction",
                    x,
                    flush=True,
                )
            clear()
    print("Successive quotients", rows, flush=True)
    print("Rank totals", totals, flush=True)
    assert rows["centre"] == [[249, 247, 0, 0, 12], [73, 73, 0, 0, 0]]
    assert totals["centre"] == [322, 320, 0, 0, 12, 31, 94, 2, 51, 20, 8, 12]
    assert totals["opposite"] == [112, 86, 5, 1, 6, 13, 34, 12, 25, 6, 1, 5]
    print(
        "Central correction rank 20 minus ambiguity 8 gives 12. Opposite phases give 6 minus 1."
    )


if __name__ == "__main__":
    run()
