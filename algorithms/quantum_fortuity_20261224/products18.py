"""Level 18. Lower cycles, differentiated terms and primitive projections."""

from functools import cache
from itertools import product
from math import lcm

from birth import cyclic
from partners18 import last_product, single_trace
from cayley import collect
from fermat import basis, character, tree, loop
from leigh import derivative, multiply, trace_relations, space, deg
from ordered18 import interval, obstruction
from singlets import single
from traces18 import echelon, eliminate, integral, modulo, rank, shift


@cache
def closed(d, g, h, y, ph, finite=True, cap=2):
    """All leading coefficients admitting the indicated lower corrections.

    Work at magnetic weight, before passing to any individual spin or sign.
    Elements of the lower identity space can occur among these coefficients.
    """
    c = (ph[1] + 2 * ph[2]) % 3
    if d + g + h < y or y < 2:
        return []
    first = basis((d, c, g, h), y, ph)
    if not first:
        return []
    pivots = {}
    ans = []
    for i in range(min(cap, d // 3), -1, -1):
        w = (d - 3 * i, c, g + i, h + i)
        if y - i < 2:
            continue
        if finite and y - i + 1 >= 5:
            for a in trace_relations(w, y - i + 1, 4):
                if character(next(iter(a))) == ph:
                    eliminate(pivots, integral(a))
        for j, t in enumerate(basis(w, y - i, ph)):
            assert (
                sum(sorted((deg[k] for a in t for k, p, m in a), reverse=True)[:3]) <= 5
            )
            v = tree(t, 4) | (loop(t, 4) if i < cap else {})
            f = lcm(*(x.denominator for x in v.values()))
            u = eliminate(pivots, integral(v), {j: f} if not i else {})
            if u:
                ans.append({first[k]: x for k, x in u.items()})
    return ans


def phases(d):
    return [f for f in product(range(3), repeat=3) if (sum(f) - d) % 3 == 0]


def factors(d, y, finite, cap=2):
    return [x for f in phases(d) for x in closed(d, 0, 0, y, f, finite, cap)]


def lower_counts():
    # Count modulo *all* incoming tree boundaries and four-colour identities.
    # The universal number here is the specialized leading image.
    expected = {
        (2, 2): (6, 6),
        (3, 2): (0, 0),
        (4, 2): (0, 0),
        (3, 3): (2, 2),
        (4, 3): (3, 3),
        (5, 3): (3, 3),
        (4, 4): (27, 27),
        (5, 4): (3, 9),
        (6, 4): (1, 2),
        (7, 5): (21, 45),
    }
    for (d, y), pair in expected.items():
        base = []
        for c in range(3):
            w = d, c, 0, 0
            if y >= 5:
                base += trace_relations(w, y, 4)
            if y >= 3:
                base.extend(integral(tree(t, 4)) for t in space(w, y - 1))
        r = rank(base)
        assert tuple(rank(base + factors(d, y, f)) - r for f in (False, True)) == pair
    print(
        "Lower undotted counts",
        list(expected.values()),
        "maximal number of outside products",
        6 * 24 + 3 * 6 + 2,
    )


def pairs(row, p, cap=2):
    """All leading binary products with the selected total dotted degrees."""
    d = 9 - 3 * p
    y = 7 - p
    for a in range(2, y // 2 + 1):
        for c, g, h in product(range(d + 1), range(p + 1), range(p + 1)):
            if c + g + h < a or d - c + 2 * p - g - h < y - a:
                continue
            for f in phases(c):
                z = tuple((w - t) % 3 for w, t in zip(row.ph, f, strict=True))
                left = closed(c, g, h, a, f, True, cap)
                if not left:
                    continue
                for b in closed(d - c, p - g, p - h, y - a, z, True, cap):
                    for v in left:
                        r = integral(row.proj(multiply(v, b)))
                        if r:
                            yield r


def leading(x, u, base, finite, ancestors):
    """Compare the survivor projection with successively smaller extension images."""
    z = modulo(base, finite)
    q = modulo(base, pairs(u, 0))
    h = rank(z)
    assert h == len(finite) - len(base) == rank(z + q)
    spaces = [modulo(base, a) for a in ancestors]
    outside = [rank(z + a) - rank(a) for a in spaces]
    primitive = [rank(z + a + q) - rank(a + q) for a in spaces]
    assert outside[-1] == h - rank(spaces[-1])
    # Leading terms with a universal one-loop completion, with no such
    # two-loop completion. Check the actual vectors, even before identities.
    if u.ph in ((1, 1, 1), (1, 2, 0)):
        check_new(u, base, z, ancestors, spaces[-1], q)
    last_product(u, base, spaces, q, closed)
    assert (h, tuple(outside), tuple(primitive)) == x
    return h, outside, primitive


def check_new(u, base, z, ancestors, last, q):
    selected = []
    if u.sign == -1:
        repeated = u.ph == (1, 2, 0)
        v = multiply(single, collect([(1, "YY" if repeated else "YZ")]))
        selected = [integral(u.proj(k)) for k in ([v] if repeated else cyclic(v))]
    if u.ph == (1, 1, 1):
        new = integral(u.proj(single_trace(u.sign)))
        # Already outside proper products at tree level.
        classic = modulo(base, pairs(u, 0, 0))
        assert rank(classic + modulo(base, [new])) == rank(classic) + 1
        selected.append(new)
    if not selected:
        return
    assert not modulo(echelon(ancestors[1]), selected)
    v = modulo(base, selected)
    assert rank(z + v) == rank(z)
    assert rank(last + q + v) == rank(last + q) + len(v)


def tail(rows, matrix, p):
    """Contributions beginning at p. Higher rows are arbitrary for this projection."""
    pivots = {}
    for j in range(3, -1, -1):
        u, t = rows[j]
        for v in t.spin:
            eliminate(pivots, shift(v, j))
        if j > p:
            for k in range(len(u.v)):
                eliminate(pivots, obstruction(matrix, j, {k: 1}))
    initial = len(pivots)
    for j in range(p, -1, -1):
        for v in rows[j][0].rel:
            eliminate(pivots, obstruction(matrix, j, v))
    identities = len(pivots)
    u = rows[p][0]
    for a in closed(9 - 3 * p, p, p - 1, 7 - p, u.ph):
        v = integral(u.proj(derivative(a, 2)))
        eliminate(pivots, obstruction(matrix, p, v))
    translations = len(pivots)
    for v in pairs(u, p):
        eliminate(pivots, obstruction(matrix, p, v))
    later = interval(rows, matrix, p + 1, 3, False) - interval(
        rows, matrix, p + 1, 3, True
    )
    return (
        identities - initial + later,
        translations - identities,
        len(pivots) - translations,
    )
