"""Six-letter projections, with all corrections and all lower product splits."""

from fermat import basis, identities, tree, loop
from leigh import deg, derivative
from ordered18 import matrices, stacked, variation, regular, apply
from products18 import closed
from short_pairs import parity, gain, products, plus
from traces18 import WIDTH, integral, eliminate, echelon, rank, shift


class Raw:
    """Full magnetic space without any spin or charge-conjugation reduction."""

    def __init__(self, d, g, h, y, ph):
        self.weight = d, (ph[1] + 2 * ph[2]) % 3, g, h
        self.v = basis(self.weight, y, ph) if d >= 0 else ()
        self.ids = []
        self.keys = {w: i for i, w in enumerate(self.v)}
        assert len(self.v) < WIDTH
        if self.v:
            base = {}
            for a in identities(self.weight, y, 4, ph):
                b = integral(self.proj(a))
                if eliminate(base, b) is None:
                    self.ids.append(b)

    def proj(self, x):
        return {self.keys[w]: v for w, v in x.items()}

    def constraints(self, finite):
        return self.ids if finite else []


def raw(d, g, ph, start=0):
    rows = []
    for p in range(4):
        s, t = (
            Raw(d - 3 * p, g + p + start, p - start, y - p, ph)
            if p >= start
            else Raw(-1, 0, 0, 0, ph)
            for y in (6, 7)
        )
        for w in s.v:
            theta = sorted((deg[i] for tr in w for i, u, v in tr), reverse=True)
            assert sum(theta[:3]) <= 5 and sum(theta[:4]) <= 8
        rows.append((s, t))
    return rows


def first_row(rows, m, change, finite):
    r, k, b = stacked(rows, m, finite=finite, carry="all")
    if not finite:
        regular(change, 3, k, b)
    w = rows[0][0].v
    cols = [{w[i]: v for i, v in col.items() if i < WIDTH} for col in k]
    return [x for x in cols if x], r


def outside(rows, m):
    delta = []
    for p, (s, t) in enumerate(rows):
        for u in s.ids:
            h = shift(apply(m[p], u, 0), p)
            h.update(shift(apply(m[p], u, 1), p + 1))
            delta.append(integral(h))
    return rank(delta)


def totals(d, g, ph, start):
    rows = raw(d, g, ph, start)
    m = matrices(rows)
    change = variation(rows, m)
    uni, r = first_row(rows, m, change, False)
    fin, f = first_row(rows, m, change, True)
    return r - f - outside(rows, m), uni, fin


def compare(a, b):
    assert len(a) == len(b) == rank(list(map(integral, a + b)))


def sector(level, ph, items):
    g = level - 14
    d = 7 - g
    w = d, (ph[1] + 2 * ph[2]) % 3, g, 0
    bottom, uni, fin = totals(d, g, ph, 0)
    upper = totals(d, g, ph, 1)[0]
    compare(uni, closed(d, g, 0, 6, ph, False))
    compare(fin, closed(d, g, 0, 6, ph, True))
    rel = list(map(integral, identities(w, 6, 4, ph)))
    boundaries = [integral(tree(v, 4)) for v in basis(w, 5, ph)]
    base = echelon(rel + boundaries)
    assert gain(base, uni) + gain(
        echelon(rel + boundaries + list(map(integral, uni))), fin
    ) == gain(base, fin)
    pu = list(products(d, g, 0, 6, ph, 2))
    pc = list(products(d, g, 0, 6, ph, 0))
    der = []
    if g:
        for v in basis((d, w[1], 0, 0), 6, ph):
            assert not tree(v, 4) and not loop(v, 4)
            der.append(derivative({v: 1}, 1))
    assert not gain(
        echelon(rel + list(map(integral, fin))),
        pu + der + uni + boundaries + list(items.values()),
    )
    ue = echelon(rel + list(map(integral, uni)))
    prod = echelon(rel + boundaries + list(map(integral, pu + der)))
    primitive = echelon(rel + list(map(integral, pu + der + uni)))
    classical = echelon(rel + list(map(integral, pc + der + uni)))
    u0 = closed(d, g, 0, 6, ph, False, 0)
    broad = echelon(rel + list(map(integral, u0 + pu + der)))
    pc0 = echelon(rel + list(map(integral, pc + der)))
    cols = list(items.values())
    assert not gain(pc0, cols)
    dims = []
    for sign in (1, -1):
        part = [parity(x, sign) for x in fin]
        dims.append(
            tuple(gain(p, part) for p in (base, ue, primitive, classical, broad))
        )
    print(
        "Level",
        level,
        ph,
        "all outside",
        bottom - upper,
        "from magnetic",
        bottom,
        upper,
        "leading +/-",
        dims,
        "candidates",
        len(cols),
        "gain",
        gain(primitive, cols),
        "classical products",
        gain(prod, cols),
        flush=True,
    )
    for name, x in items.items():
        assert parity(x, 1 if level == 14 else -1) == x
        assert gain(echelon(rel + list(map(integral, u0))), [x]) == 1
        if level == 15:
            if len(name) == 2 and name[0][0] == name[0][1]:
                assert not gain(prod, [x])
            elif len(name) == 3:
                if name[0] == name[2]:
                    assert not gain(prod, [x])
                elif name[0] == name[1] or name[1] == name[2]:
                    pair = (name[0], name[2]), name[1]
                    assert not gain(prod, [plus(x, -4, items[pair])])
    assert gain(primitive, cols) == gain(broad, cols) == gain(prod, cols)
    assert gain(primitive, cols) == sum(a[2] - a[3] for a in dims)
    return dims, bottom - upper
