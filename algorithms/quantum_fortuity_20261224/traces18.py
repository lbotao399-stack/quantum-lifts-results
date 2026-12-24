"""Exact integer elimination and spin-zero trace spaces for the four-colour calculation."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import gcd, lcm

from fermat import basis
from leigh import ferm, normal, odd
from singlets import rotate
from twined import partitions, signed

# Dictionary keys are integer positions within a row. Stacked matrices reserve
# WIDTH consecutive positions for each Taylor degree, checked before use.
WIDTH = 5000


def shift(a, p):
    return {i + p * WIDTH: x for i, x in a.items()}


def integral(a):
    scale = lcm(*(x.denominator for x in a.values()))
    return {i: int(x * scale) for i, x in a.items() if x}


def primitive(a):
    d = gcd(*a.values())
    return {i: x // d for i, x in a.items()} if d > 1 else a


def eliminate(pivots, a, b=None, *, insert=True):
    """Reduce a column a, optionally carrying b through every column operation.

    With insertion, None denotes a new pivot. A dependence returns its column
    of carried coefficients up to a common nonzero multiple. With insert=False
    the residual is returned instead. All columns use exact integers.
    """
    if b is None:
        b = {}
    a = a.copy()
    while a:
        k = min((t for t in a if t in pivots), key=lambda t: pivots[t][0], default=None)
        if k is None:
            if not insert:
                return primitive(a)
            k = min(
                a, key=lambda i: (i // WIDTH if isinstance(i, int) else 0, abs(a[i]), i)
            )
            d = gcd(*a.values(), *b.values())
            if a[k] < 0:
                d = -d
            if d != 1:
                a = {i: x // d for i, x in a.items()}
                b = {i: x // d for i, x in b.items()}
            pivots[k] = (len(pivots), a, b)
            return None
        _, r, t = pivots[k]
        u, v = r[k], -a[k]
        if u != 1:
            a = {i: x * u for i, x in a.items()}
            b = {i: x * u for i, x in b.items()}
        for f, g in ((a, r), (b, t)):
            for i, x in g.items():
                z = f.get(i, 0) + v * x
                if z:
                    f[i] = z
                else:
                    f.pop(i, None)
        if u != 1:
            d = gcd(*a.values(), *b.values())
            if d > 1:
                a = {i: x // d for i, x in a.items()}
                b = {i: x // d for i, x in b.items()}
    return b if insert else {}


def echelon(cols):
    p = {}
    for a in sorted(cols, key=len):
        eliminate(p, a)
    return p


def rank(cols):
    return len(echelon(cols))


def modulo(pivots, cols):
    return [r for a in cols if (r := eliminate(pivots, a, insert=False))]


@cache
def reverse(v):
    s = 1
    for t in v:
        k = sum(ferm[i] for i, p, m in t)
        s *= (-1) ** (k * (k - 1) // 2 + sum(i >= 6 for i, p, m in t))
    k, e = normal(tuple(t[::-1] for t in v))
    assert e
    return k, s * e


@cache
def flip(v):
    k, e = normal(tuple(tuple((i, m, p) for i, p, m in t) for t in v))
    assert e
    return k, e


@cache
def project(v, sign, parity):
    """Coinvariants of transpose and exchange of dotted directions."""
    u, z = reverse(v)
    a, b = flip(v)
    t, q = flip(u)
    orbit = [(v, 1), (u, z * sign), (a, b * parity), (t, q * z * sign * parity)]
    k, e = min(orbit)
    return (None, 0) if (k, -e) in orbit else (k, e)


def cycles(a):
    rows = []
    rem = set(range(len(a)))
    while rem:
        j = min(rem)
        row = []
        while j in rem:
            row.append(j)
            rem.remove(j)
            j = a[j]
        rows.append(tuple(row))
    return tuple(rows)


ALTERNATING = [(c, (-1) ** (5 - len(c))) for c in map(cycles, permutations(range(5)))]


@cache
def patterns(lengths, parities):
    out = []
    for perm, f in ALTERNATING:
        if any(len(a) == 1 and lengths[a[0]] == 1 for a in perm):
            continue
        seq = [j for cycle in perm for j in cycle if parities[j]]
        inv = sum(i > j for k, i in enumerate(seq) for j in seq[k + 1 :])
        out.append((perm, f * (-1) ** inv))
    return out


def arrangements(w):
    if not w:
        yield ()
        return
    for i, c in enumerate(w):
        if i and w[i - 1] == c:
            continue
        for v in arrangements(w[:i] + w[i + 1 :]):
            yield (c,) + v


@cache
def divide(sizes, t):
    """Unordered sets of blocks at prescribed sizes, before ordering each block."""
    if len(sizes) == 1:
        return ((t,),)
    z = []
    for a in combinations(range(len(t)), sizes[0]):
        if any(k > 0 and t[k - 1] == t[k] and k - 1 not in a for k in a):
            continue
        b = tuple(t[k] for k in a)
        for r in divide(sizes[1:], tuple(u for k, u in enumerate(t) if k not in a)):
            if sizes[0] > sizes[1] or b <= r[0]:
                z.append((b,) + r)
    return tuple(z)


def cuts(t):
    for sizes in partitions(len(t)):
        if len(sizes) < 5:
            continue
        for parts in divide(sizes, t):
            for r in product(*(tuple(arrangements(x)) for x in parts)):
                if any(a > b and sorted(a) == sorted(b) for a, b in zip(r, r[1:])):
                    continue
                for chosen in combinations(range(len(r)), 5):
                    if any(len(x) == 1 and j not in chosen for j, x in enumerate(r)):
                        continue
                    yield (
                        tuple(r[i] for i in chosen),
                        tuple(x for i, x in enumerate(r) if i not in chosen),
                    )


def relations(key):
    """Antisymmetrize five defining colour lines with arbitrary spectator traces."""
    for r, e in cuts(key):
        v = Counter()
        for perm, s in patterns(tuple(map(len, r)), tuple(map(odd, r))):
            k, q = normal(e + tuple(sum((r[j] for j in a), ()) for a in perm))
            if q:
                v[k] += q * s
        if any(v.values()):
            yield v


class Row:
    def __init__(self, sign, ph, p, y):
        self.sign = sign
        self.ph = ph
        self.parity = (-1) ** p
        self.weight = (9 - 3 * p, (ph[1] + 2 * ph[2]) % 3, p, p)
        words = basis(self.weight, y, ph) if y >= 2 else ()
        self.v = [k for k in words if project(k, sign, self.parity)[0] == k]
        self.idx = {k: i for i, k in enumerate(self.v)}
        assert len(self.v) < WIDTH
        self.spin = []
        pivots = {}
        if p >= 2 and y >= 2:
            for k in basis(self.weight[:2] + (p + 2, p - 2), y, ph):
                a = integral(self.proj(rotate(rotate({k: 1}, False), False)))
                if eliminate(pivots, a) is None:
                    self.spin.append(a)
        self.n = len(self.v) - len(self.spin)
        assert self.n == abs(signed(9, sign)[y, p, ph])
        # The independent cycle count fixes the exact rank. Stop only once
        # projected identities attain that count.
        self.rel = []
        self.fin = abs(signed(4, sign)[y, p, ph])
        if self.fin < self.n:
            seen = set()
            for t in sorted({tuple(sorted(sum(v, ()))) for v in self.v}):
                if t in seen:
                    continue
                seen.add(tuple(sorted((i, m, j) for i, j, m in t)))
                for col in relations(t):
                    a = integral(self.proj(col))
                    if eliminate(pivots, a) is None:
                        self.rel.append(a)
                    if self.n - len(self.rel) == self.fin:
                        break
                if self.n - len(self.rel) == self.fin:
                    break
        assert self.n - len(self.rel) == self.fin

    def proj(self, col):
        out = Counter()
        for k, x in col.items():
            j, a = project(k, self.sign, self.parity)
            if a:
                out[self.idx[j]] += a * x
        return {k: x for k, x in out.items() if x}

    def constraints(self, finite):
        return self.spin + self.rel if finite else self.spin
