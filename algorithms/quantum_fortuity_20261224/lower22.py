"""All proper products relevant to the six-colour undotted level-22 test."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import lcm

from census import clear as clear_lower
from couplings import add
from fermat import basis
from leigh import deg, multiply, split
from products18 import phases
from traces18 import echelon, eliminate, integral, project, reverse
from triangle import one
from twined import centralizer, colour, partitions
from words22 import PHASE, char, clear, identities


def projection(col, sign, p):
    z = Counter()
    for w, x in col.items():
        k, c = project(w, sign, (-1) ** p)
        if c:
            z[k] += x * c
    return {k: c for k, c in z.items() if c}


def size(d, y, ph, sign, p, n):
    """Independent character count without a permutation of the flavours."""
    r = Fraction(0)
    for cycle in partitions(y):
        for tr, flip in product(range(2), repeat=2):
            z = char(cycle, tr, 0, flip).get((d - 3 * p, p, p, ph), 0)
            r += Fraction(
                z * sign**tr * (-1) ** (p * flip) * colour(cycle, n, tr),
                4 * centralizer(cycle),
            )
    assert r.denominator == 1
    return int(r)


def leading(d, y, ph, sign):
    q = (ph[1] + 2 * ph[2]) % 3

    def entries(p, length):
        return basis((d - 3 * p, q, p, p), length, ph)

    def relations(p, length):
        if length <= 6:
            return []
        piv = {}
        for t in sorted({tuple(sorted(sum(x, ()))) for x in entries(p, length)}):
            for col in identities(t, 6):
                eliminate(piv, integral(projection(col, sign, p)))
        assert len(piv) == size(d, length, ph, sign, p, 10) - size(
            d, length, ph, sign, p, 6
        )
        return [x for _, x, _ in piv.values()]

    def words(p):
        v = sorted(w for w in entries(p, y - p) if project(w, sign, (-1) ** p)[0] == w)
        assert len(v) == size(d, y - p, ph, sign, p, 10)
        return v

    first = words(0)
    if not first:
        return [], []
    base = echelon(
        relations(0, y)
        + [
            integral(projection(split(v, 6, None, 1), sign, 0))
            for v in entries(0, y - 1)
        ]
    )
    cols = []
    rels = []
    for p in range(d // 3, -1, -1):
        rels += relations(p, y - p + 1)
        for i, v in enumerate(words(p)):
            sizes = sorted((deg[k] for tr in v for k, g, h in tr), reverse=True)
            assert sum(sizes[:3]) < 6
            z = projection(split(v, 6, None, 1), sign, p)
            g = projection(one(v, 6, None, 1), sign, p + 1) if p < d // 3 else {}
            cols.append((p, i, z, g))
    cols.sort(key=lambda item: (-item[0], len(item[2]), len(item[3]), item[1]))

    def cycles(finite):
        piv = echelon(rels) if finite else {}
        out = []
        for p, j, z, g in cols:
            a = z | g
            t = eliminate(
                piv,
                integral(a),
                {j: lcm(*(x.denominator for x in a.values()))} if not p else {},
            )
            if t:
                col = {first[k]: v for k, v in t.items()}
                if eliminate(base, col) is None:
                    x = {}
                    for w, c in col.items():
                        k, e = reverse(w)
                        add(x, c, {w: 1})
                        add(x, c * sign * e, {k: 1})
                    out.append(integral(x))
        return out

    tree = base.copy()
    u = cycles(False)
    f = cycles(True) if rels else []
    if f:
        assert (d, y, ph, sign) == (9, 7, (0, 0, 0), -1)
        # The extra state already needed a finite trace identity at tree level.
        piv = {}
        for p, j, z, g in cols:
            if p:
                continue
            t = eliminate(
                piv, integral(z), {j: lcm(*(x.denominator for x in z.values()))}
            )
            if t:
                eliminate(tree, {first[k]: v for k, v in t.items()})
        assert eliminate(tree, integral(projection(f[0], sign, 0))) is None
    clear()
    clear_lower()
    return u, f


EXPECTED = {
    (9, 7, (0, 1, 2), -1): (13, 0),
    (9, 7, (2, 2, 2), -1): (9, 0),
    (9, 7, (0, 0, 0), -1): (12, 1),
    (8, 6, (1, 2, 2), 1): (0, 0),
    (8, 6, (1, 2, 2), -1): (0, 0),
    (7, 6, (0, 2, 2), 1): (2, 0),
    (7, 6, (0, 0, 1), 1): (2, 0),
}


def extra_product():
    # Only lengths six and seven can have an output identity in the calculation.
    data = {}
    for d, y in ((2, 2), (3, 2), (3, 3), (4, 3)):
        for ph in phases(d):
            for sign in (-1, 1):
                u, f = leading(d, y, ph, sign)
                assert not f
                if u:
                    p = tuple((k - i) % 3 for k, i in zip(PHASE, ph, strict=True))
                    data[11 - d, 9 - y, p, -sign] = u
    assert len(data) == 11 and all(len(u) == 1 for u in data.values())
    keys = {(d, y, tuple(sorted(ph)), s) for d, y, ph, s in data}
    assert keys == set(EXPECTED)
    product_column = None
    for key in sorted(keys):
        u, f = leading(*key)
        assert (len(u), len(f)) == EXPECTED[key]
        if f:
            assert product_column is None
            product_column = multiply(data[key][0], f[0])
    assert product_column
    print(
        "Lower pairings",
        len(data),
        "representatives",
        len(keys),
        "extra products",
        1,
        flush=True,
    )
    return product_column
