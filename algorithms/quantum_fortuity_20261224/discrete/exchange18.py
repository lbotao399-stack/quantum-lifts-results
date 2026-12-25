"""Impose exchange of X and Y on the complete level-18 transfer spaces."""

from collections import Counter
from functools import cache
from birth import substitute
from census import clear, identities
from ordered18 import apply, first, interval, matrices, spaces, stacked, obstruction
from primary18 import derivative_columns
from traces18 import WIDTH, echelon, eliminate, integral, modulo, project, rank, shift
from twined import PHASES, signed


@cache
def exchange(word, sign, parity):
    ((v, z),) = substitute({word: 1}, (1, 0, 2)).items()
    k, a = project(v, sign, parity)
    assert a
    return k, a * z


class Invariant:
    """Coinvariants of a signed involution, identified with invariants by averaging."""

    def __init__(self, row, even):
        self.old = row
        self.positions = {}
        self.selected = []
        self.v = []
        for i, t in enumerate(row.v):
            k, a = exchange(t, row.sign, row.parity)
            assert exchange(k, row.sign, row.parity) == (t, a)
            if k > t or (k == t and a == even):
                self.positions[i] = (len(self.v), 1)
                self.selected.append(i)
                self.v.append(t)
            if k < t:
                self.positions[i] = (self.positions[row.idx[k]][0], a * even)
        self.spin = []
        self.rel = []
        piv = {}
        for cols, out in [(row.spin, self.spin), (row.rel, self.rel)]:
            for col in cols:
                v = integral(self.proj(col))
                if eliminate(piv, v) is None:
                    out.append(v)
        self.n = len(self.v) - len(self.spin)
        self.fin = self.n - len(self.rel)

    def proj(self, v):
        x = Counter()
        for i, c in v.items():
            if i in self.positions:
                j, s = self.positions[i]
                x[j] += s * c
        return {i: b for i, b in x.items() if b}

    def constraints(self, finite):
        return self.spin + self.rel if finite else self.spin


def restrict(data, ordinary):
    if ordinary:
        return data

    @cache
    def small(w):
        return Invariant(w, 1)

    out = {}
    for g, (r, m) in data.items():
        new = [(small(a), small(b)) for a, b in r]
        cols = []
        for p, (u, t) in enumerate(new):
            line = []
            for i in u.selected:
                a, b = m[p][i]
                line.append((t.proj(a), new[p + 1][1].proj(b) if p < 3 else {}))
            cols.append(line)
        out[g] = new, cols
    return out


def parent(row, g, p, fin, depth, ordinary):
    if ordinary:
        return derivative_columns(row, g, p, fin, depth)
    return [
        integral(row.proj(v)) for v in derivative_columns(row.old, g, p, fin, depth)
    ]


def translations(data, g, fin, ordinary):
    rows, m = data[g]
    prev, b = data[g - 1]
    inc = first(prev, b, fin)[1]
    n = [0, 0]
    for p in range(1, 4):
        u = rows[p][0]
        base = echelon(u.constraints(fin) + [integral(a) for a, _ in b[p]])
        for depth in (0, 1):
            den = base.copy()
            if depth:
                _, ker, _ = stacked(prev, b, p - 1, p - 1, fin, carry="all")
                for a in ker:
                    x = {k % WIDTH: y for k, y in a.items()}
                    eliminate(den, integral(apply(b[p - 1], x, 1)))
                assert len(den) == len(base) + inc[p - 1]
            z = parent(u, g, p, fin, depth if g == 7 else 0, ordinary)
            n[depth] += rank(modulo(den, z))
    return n


def dimensions(data, fin):
    """Incoming/outgoing ranks in the three pages, by grade five through nine."""
    result = []
    ranks = {}
    for g in range(4, 9):
        rows, m = data[g]
        a, b = first(rows, m, fin)
        # The previous full-space calculation excludes any further increment at
        # grade six (with its direct term). The other increments are checked here.
        r = sum(a)
        t = r + sum(b)
        last = t
        if g in (7, 8):
            last = interval(rows, m, 0, 3, fin)
            assert last >= t
            if fin or g == 8:
                assert last == t
        ranks[g] = (r, t, last)
    ranks[9] = (0, 0, 0)
    for g in range(5, 10):
        n = sum((u.fin if fin else u.n) for _, u in data[g - 1][0])
        vals = [n - a - b for a, b in zip(ranks[g - 1], ranks[g], strict=True)]
        assert min(vals) >= 0
        result.append(vals)
    return result


def census(sign, i):
    raw = {}
    for g in range(4, 9):
        r = spaces(sign, PHASES[i], g)
        raw[g] = r, matrices(r)
    ordinary = i == 3
    data = restrict(raw, ordinary)
    ans = []
    for fin in (True, False):
        d = dimensions(data, fin)
        g = (9 if fin else 7) if sign < 0 else (6 if fin else 8)
        if g == 9:
            assert d[0] == [0, 0, 0]
            dr = [0, 0]
        else:
            dr = translations(data, g, fin, ordinary)
        y = [a - dr[min(j, 1)] for j, a in enumerate(d[g - 5])]
        print(
            "C",
            sign,
            "phase",
            PHASES[i],
            "finite" if fin else "universal",
            "primary ceiling grade",
            g,
            y,
            "translations",
            dr,
            flush=True,
        )
        ans.extend(y)
        ans.append(d[2][-1])
    r, m = data[7]
    outside = (
        interval(r, m, 0, 3, False) - interval(r, m, 0, 3, True) - identities(r, m)
    )
    ans.append(outside)
    # Direct translation rank in the fortuitous quotient, from the last row down.
    removed = 0
    for p in (2, 1):
        piv = {}
        for j in range(3, -1, -1):
            for col in r[j][1].spin:
                eliminate(piv, shift(col, j))
            if j > p:
                for k in range(len(r[j][0].v)):
                    eliminate(piv, obstruction(m, j, {k: 1}))
        for j in range(p, -1, -1):
            for v in r[j][0].rel:
                eliminate(piv, obstruction(m, j, v))
        old = len(piv)
        for x in parent(r[p][0], 7, p, True, 2, ordinary):
            eliminate(piv, obstruction(m, p, x))
        removed += len(piv) - old
    ans.append(removed)
    print(
        "C",
        sign,
        "phase",
        PHASES[i],
        "finite and universal survivors, outside, derivatives",
        ans[3],
        ans[7],
        outside,
        removed,
        flush=True,
    )
    clear()
    exchange.cache_clear()
    return ans


def index(s):
    raw = []
    charged = []
    for j, h in ((18, 0), (15, 1), (12, 0)):
        a, b = [sum(signed(4, s, ins, j, h).values()) for ins in (False, True)]
        assert (a + b) % 2 == 0
        raw.append((a + b) // 2)
        # The two nontrivial D characters are interchanged. The invariant
        # combination has the dimension of either character.
        parts = [
            sum(
                x
                for (_, _, ph), x in signed(4, s, False, j, h).items()
                if (ph[0] - ph[1]) % 3 == k
            )
            for k in (1, 2)
        ]
        assert parts[0] == parts[1]
        charged.append(parts[0])
    value = raw[0] - raw[1] + raw[2]
    print("C", s, "exchange-even signed components", raw, "primary", value)
    pair = charged[0] - charged[1] + charged[2]
    assert (raw, pair) == (([191, -78, -36], 153) if s < 0 else ([-166, 143, 64], -171))
    print("C", s, "exchanged nontrivial D charges", charged, "primary", pair)
    return value, pair


def run():
    gaps = {}
    for sign in (-1, 1):
        index_value, pair = index(sign)
        a = [0] * 10
        for i in (0, 1, 2, 3):
            z = census(sign, i)
            a = [x + y * (3 if i == 3 else 1) for x, y in zip(a, z, strict=True)]
        assert a == (
            [93, 85, 85, 286, 127, 97, 85, 89, 197, 33]
            if sign < 0
            else [21, 20, 20, 124, 232, 118, 118, 123, 5, 4]
        )
        print("Totals", sign, index_value, a, flush=True)
        gap = [abs(index_value) - a[j] - a[j + 4] for j in range(3)]
        charged = [abs(pair) - 3 * (z[j] + z[j + 4]) for j in range(3)]
        assert charged == ([6, 33, 39] if sign < 0 else [12, 75, 75])
        gaps[sign] = gap, charged
        print("Primary gaps, total and charged", gap, charged, flush=True)
        print(
            "Ordered grade seven: finite, image, outside, derivatives, primitive",
            a[3],
            a[3] - a[8],
            a[8],
            a[9],
            a[8] - a[9],
        )
    neg, pos = gaps[-1][0], gaps[1][0]
    signed = [
        max(0, x - 11) + max(0, y - p)
        for x, y, p in zip(neg, pos, [12, 0, 0], strict=True)
    ]
    paired = [x - 11 + max(y, z) for x, y, z in zip(neg, pos, gaps[1][1], strict=True)]
    products = [x + 11 for x in paired]
    assert (signed, paired, products) == ([2, 147, 159], [14, 147, 159], [25, 158, 170])
    print(
        "Bounds from C",
        signed,
        "also resolving D pairs",
        paired,
        "also preserving products",
        products,
    )


if __name__ == "__main__":
    run()
