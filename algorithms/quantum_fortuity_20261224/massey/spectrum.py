"""Full ranks and product obstructions at the two sets of physical charges."""

from itertools import permutations
from birth import substitute
from couplings import add
from census import clear
from fermat import tree, action
from leigh import deg, multiply
from ordered18 import obstruction, matrices
from products18 import closed, phases
from traces18 import echelon, shift, reverse, eliminate, integral
from leading import raw, Raw, sector
from short_pairs import gain, parity, plus, order
import later


def incoming(r, ph, start, d, g):
    return [
        (
            Raw(d - 3 * p, g + p + start, p - start, 5 - p, ph)
            if p >= start
            else Raw(-1, 0, 0, 0, ph),
            r[p][0],
        )
        for p in range(4)
    ]


def signs(r, mat, sign):
    """Form every column in the given eigenspace, without a choice of complement."""
    base = echelon([shift(v, p) for p, (s, t) in enumerate(r) for v in t.ids])
    wbase = echelon([shift(v, p) for p, (s, t) in enumerate(r) for v in s.ids])
    n, k, h, i = len(wbase), len(base), {}, {}
    for p, (s, t) in enumerate(r):
        for w in s.v:
            other, sg = reverse(w)
            if other < w:
                continue
            v = s.proj(plus({w: 1}, sign * sg, {other: 1}))
            eliminate(wbase, shift(v, p))
            u = obstruction(mat, p, v)
            eliminate(h, u)
            eliminate(base, u)
        for a in s.ids:
            x = {}
            for j, c in a.items():
                add(x, c, parity({s.v[j]: 1}, sign))
            eliminate(i, obstruction(mat, p, s.proj(x)))
    return len(wbase) - n, len(base) - k, len(h) - len(base) + k - len(i)


def products(d, g, ph):
    """Only a length-four leg has any possible variation before identities."""
    for h in range(g + 1):
        for f in phases(5 - h):
            k = tuple((x - y) % 3 for x, y in zip(ph, f, strict=True))
            for a in closed(5 - h, h, 0, 4, f, True):
                x = action(a, 4, tree)
                if not x:
                    continue
                for b in closed(d - 5 + h, g - h, 0, 2, k, True):
                    u = multiply(x, b)
                    if u:
                        assert all(
                            i < 3 or i == 7 for w in u for tr in w for i, p, m in tr
                        )
                        assert parity(u, (-1) ** g) == u
                        yield u


def quotient(d, g, ph, r, m, items, target, singlets):
    ids = echelon([obstruction(m, p, v) for p, (s, t) in enumerate(r) for v in s.ids])
    t = r[0][1]
    cols = [t.proj(v) for v in products(d, g, ph)]
    base = ids.copy()
    for x in cols:
        eliminate(base, integral(x))

    def connection(v, p=0):
        return shift(r[p][1].proj(action(v, 4, tree)), p)

    a = {name: connection(x) for name, x in items.items()}
    if g:
        for name, v in a.items():
            if len(name) == 2:
                pair, _ = name
                assert gain(base, [v]) == int(pair[0] != pair[1])
            else:
                assert gain(base, [v]) == 1
                if len(set(name)) == 2:
                    mixed = ((name[0], name[2]), name[1])
                    assert not gain(base, [plus(v, -4, a[mixed])])
    late = []
    if ph == (1, 0, 0):
        late = [connection(v, 1) for v in singlets]
        assert gain(base, late) == 2
        # Check that the common partner is nonzero on the tree page.
        dest = r[2][1]
        tree_base = echelon(dest.ids + [integral(v) for v, b in m[2]])
        assert gain(tree_base, [dest.proj(target)]) == 1
    if ph == (0, 0, 0):
        z = later.doublet()[0]
        late = [connection(substitute(z, order(i)), 1) for i in range(3)]
        assert gain(ids, late) == 3 and gain(base, late) == 1
        for i, col in enumerate(late):
            # Three equal contributions in the cyclic sum. Test each cube.
            assert not gain(base, [plus(a[i, i, i], -576, col), plus(col, -1, late[0])])
    extra = list(a.values())
    print(
        "Product columns",
        len(cols),
        "rank",
        len(base) - len(ids),
        "triple rank",
        gain(base, extra),
        "additional dotted rank",
        gain(base, extra + late) - gain(base, extra),
        flush=True,
    )
    return len(base) - len(ids), gain(base, extra), gain(base, extra + late)


def block(g, ph, items, short):
    d = 7 - g
    totals = [[0, 0, 0, 0], [0, 0, 0, 0]]
    for start in (0, 1):
        r = raw(d, g, ph, start)
        b = incoming(r, ph, start, d, g)
        for s, v in b:
            for w in s.v:
                assert (
                    sum(sorted([deg[i] for t in w for i, p, m in t], reverse=True)[:3])
                    <= 5
                )
        m = matrices(r)
        o = matrices(b)
        for z, sign in enumerate((1, -1)):
            col, out, ext = signs(r, m, sign)
            pre, inc, other = signs(b, o, sign)
            for i, n in enumerate((col, inc, out, ext)):
                totals[z][i] += (-1) ** start * n
        if not start:
            nprod, triple, joint = quotient(d, g, ph, r, m, items, *short[1:])
            if ph == (0, 0, 0):
                later.boundary(r, b, o, short[0])
    pairs = [(a - b - c, q) for a, b, c, q in totals]
    print(
        "Full +/- (cochains, in, out, outside)",
        totals,
        "survivors and outside",
        pairs,
        flush=True,
    )
    return tuple(pairs), nprod, triple, joint


# (surviving, outside) for both signs, product rank, triple rank,
# rank after adjoining the two extra dotted singlets where applicable.
EXPECTED = {
    (14, (1, 0, 0)): (((11, 9), (4, 0)), 5, 2, 4),
    (14, (2, 1, 1)): (((16, 8), (9, 0)), 4, 2, 2),
    (14, (2, 2, 0)): (((9, 7), (2, 0)), 3, 1, 1),
    (15, (0, 0, 0)): (((30, 0), (9, 9)), 8, 1, 1),
    (15, (1, 1, 1)): (((44, 3), (16, 12)), 8, 4, 4),
    (15, (2, 1, 0)): (((33, 1), (8, 7)), 6, 1, 1),
    (15, (2, 2, 2)): (((29, 0), (2, 0)), 0, 0, 0),
}


def count(groups):
    short = later.short_targets()
    allrows = {14: [0] * 6, 15: [0] * 6}
    for (level, ph), expected in EXPECTED.items():
        items = groups.get((level, ph), {})
        leading, outside = sector(level, ph, items)
        result = block(level - 14, ph, items, short)
        assert result == expected
        pairs, nprod, triple, joint = result
        assert sum(v[1] for v in pairs) == outside
        primitive = outside - nprod
        assert primitive == sum(v[2] for v in leading) + {
            (1, 0, 0): 2,
            (0, 0, 0): 1,
        }.get(ph, 0)
        total = sum(v[0] for v in pairs)
        for i, x in enumerate(
            (total, total - outside, outside, nprod, primitive, triple)
        ):
            allrows[level][i] += len(set(permutations(ph))) * x
        clear()
    print(
        "Full counts (survive, extend, outside, products, primitive, triples)", allrows
    )
    assert allrows == {14: [153, 81, 72, 36, 36, 15], 15: [376, 304, 72, 52, 20, 11]}
