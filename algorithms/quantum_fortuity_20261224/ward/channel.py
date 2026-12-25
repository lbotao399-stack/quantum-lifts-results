"""Flavour-invariant, negative-transpose right singlets at level eighteen."""

from collections import Counter
from functools import cache
from itertools import permutations

from birth import substitute
from census import clear
from colour18 import weighted
from composites.classify import projected
from couplings import add
from ordered18 import apply, first, matrices, opposite, spaces, stacked
from primary18 import derivative_columns
from short_pairs import gain
from traces18 import WIDTH, echelon, eliminate, integral, project, shift
from twined import PHASES


@cache
def orbit(t):
    values = []
    for g in permutations(range(3)):
        ((v, k),) = substitute({t: 1}, g).items()
        r, a = project(v, -1, (-1) ** sum(p for w in v for i, p, m in w))
        assert a
        values.append((r, k * a))
    x, s = min(values)
    return (None, 0) if (x, -s) in values else (x, s)


class Invariant:
    def __init__(self, row):
        self.old = row
        self.v = [t for t in row.v if orbit(t)[0] == t]
        idx = {t: i for i, t in enumerate(self.v)}
        self.positions = {}
        self.selected = [row.idx[t] for t in self.v]
        for i, t in enumerate(row.v):
            j, s = orbit(t)
            if s:
                self.positions[i] = idx[j], s
        self.spin = [
            a
            for _, a, _ in echelon(
                [integral(self.reduce(x)) for x in row.spin]
            ).values()
        ]
        base = echelon(self.spin)
        self.rel = []
        for z in row.rel:
            v = integral(self.reduce(z))
            if eliminate(base, v) is None:
                self.rel.append(v)
        self.n = len(self.v) - len(self.spin)
        self.fin = self.n - len(self.rel)

    def reduce(self, v):
        u = Counter()
        for i, x in v.items():
            if i in self.positions:
                j, s = self.positions[i]
                u[j] += x * s
        return {i: x for i, x in u.items() if x}

    def proj(self, v):
        return self.reduce(self.old.proj(v))

    def constraints(self, finite):
        return self.spin + self.rel if finite else self.spin


def restrict(small, matrix):
    return [
        [
            (
                b.reduce(matrix[p][i][0]),
                small[p + 1][1].reduce(matrix[p][i][1]) if p < 3 else {},
            )
            for i in a.selected
        ]
        for p, (a, b) in enumerate(small)
    ]


def block(i, grade):
    rows = spaces(-1, PHASES[i], grade)
    small = [(Invariant(a), Invariant(b)) for a, b in rows]
    return small, restrict(small, matrices(rows, classical=grade != 7))


def split_images(u, b, p, finite):
    return u.constraints(finite) + [integral(v) for v, t in b[p]]


def translations(u, grade, p, finite=True):
    if not p:
        return []
    return [
        integral(u.reduce(v)) for v in derivative_columns(u.old, grade, p, finite, 0)
    ]


def compare_colour(i, r, m):
    """Tree split and two induced maps on *all* source classes, in weighted bases."""
    full = spaces(-1, PHASES[i], 7)
    matrices_n = [restrict(r, weighted(full, n)) for n in (5, 8)]
    for a in matrices_n:
        for p in range(4):
            assert [x for x, y in a[p]] == [x for x, y in m[p]]
    # First maps are affine in inverse colour squared.
    for p in (0, 1):
        den = echelon(r[p + 1][1].spin + [integral(x) for x, y in m[p + 1]])
        for t in projected(r, m, p, p):
            y = apply(m[p], t, 1)
            for a in matrices_n:
                assert not gain(den, [add(apply(a[p], t, 1), -1, y)])
    # Fix one linear section of the middle split. Second maps are quadratic.
    _, ker, split = stacked(r, m, 1, 1, carry="all")
    target = echelon(
        r[2][1].spin
        + [integral(c) for c, y in m[2]]
        + [integral(apply(m[1], {j % WIDTH: q for j, q in a.items()}, 1)) for a in ker]
    )

    def residual(x, a):
        u = opposite(split, shift(apply(a[0], x, 1), 1))
        return apply(a[1], {j % WIDTH: q for j, q in u.items()}, 1)

    for t in projected(r, m, 0, 1):
        y = residual(t, m)
        for a in matrices_n:
            assert not gain(target, [add(residual(t, a), -1, y)])


def one(i):
    prev, b = block(i, 5)
    low, inc = block(i, 6)
    r, m = block(i, 7)
    nxt, out = block(i, 8)
    compare_colour(i, r, m)
    for left, right in ((prev, low), (low, r), (r, nxt)):
        for (_, u), (v, _) in zip(left, right, strict=True):
            assert u.old is v.old and u.v == v.v
    # Include all incoming tree classes at t=3 and all their translations.
    t3 = []
    for p, (u, _) in enumerate(low):
        den = echelon(split_images(u, b, p, True))
        n = gain(den, projected(low, inc, p, p, True))
        assert gain(den, translations(u, 6, p)) == n
        t3.append(n)
    assert t3 == [0, 0, (2, 2, 0)[i], 0]
    print("Phase", PHASES[i], "finite t=3, all translations", t3)
    q = []
    z = []
    for p, (u, _) in enumerate(r):
        large = echelon(split_images(u, inc, p, False))
        finite = echelon(split_images(u, inc, p, True))
        den = echelon(split_images(u, inc, p, True) + translations(u, 7, p))
        final = 2 if p < 2 else p
        early = projected(r, m, p, p)
        allowed = projected(r, m, p, final)
        k = gain(large, allowed)
        assert gain(den, allowed) == k
        q.append((gain(large, early), gain(den, early), k))
        z.append((gain(finite, projected(r, m, p, p, True)), len(den) - len(finite)))
    assert (
        q
        == [
            [(4, 3, 3), (3, 3, 2), (0, 0, 0), (0, 0, 0)],
            [(10, 10, 7), (5, 3, 2), (0, 0, 0), (0, 0, 0)],
            [(3, 3, 3), (0, 0, 0), (0, 0, 0), (0, 0, 0)],
        ][i]
    )
    assert (
        z
        == [
            [(9, 0), (8, 2), (1, 1), (0, 0)],
            [(16, 0), (15, 6), (0, 0), (0, 0)],
            [(7, 0), (0, 0), (0, 0), (0, 0)],
        ][i]
    )
    print(
        "t=2 before identities, tree evaluation modulo derivatives, allowed and injective",
        q,
    )
    print("t=2 finite tree, translated", z)
    u = r[0][0]
    assert (
        gain(echelon(split_images(u, inc, 0, False)), projected(r, m, 0, 1)) == q[0][0]
    )
    # Show the opposite-statistics primary space is present without using it
    # to infer the fate of any named source.
    u = nxt[1][0]
    den = echelon(split_images(u, m, 1, True))
    t = projected(nxt, out, 1, 1, True)
    sizes = gain(den, t), gain(den, translations(u, 8, 1))
    assert sizes == [(5, 3), (7, 3), (12, 5)][i]
    print("t=1 finite single dot pair, tree and translated", sizes)
    _, d = first(r, m, False)
    assert d == [0, (1, 3, 0)[i], 0]
    print("Weighted induced maps agree at 4,5,8. First ranks", d)
    clear()
    orbit.cache_clear()


def run():
    for i in range(3):
        one(i)
