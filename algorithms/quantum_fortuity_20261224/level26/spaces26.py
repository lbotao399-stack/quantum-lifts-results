"""Level 26. Signed trace words, two independent character counts and finite identities."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, product
from random import Random

from flint import nmod_mat

from leigh import deg, ferm
from twined import centralizer, colour, partitions
from words22 import SWAP, clear, identities, jets, project_column, projection, words

MIXED = (2, 1, 1)
DIAGONAL = (0, 2, 2)


def letters(d, length, phase, p):
    for ghosts in range(min(2 * p, length) + 1):
        for a in combinations_with_replacement(range(7), length - ghosts):
            if sum(deg[i] for i in a) != d - 3 * p:
                continue
            if (
                tuple(
                    sum(deg[i] for i in a if i < 6 and i % 3 == j) % 3 for j in range(3)
                )
                == phase
            ):
                yield a + (7,) * ghosts


def change(v, swap, flip):
    i, g, h = v
    return (SWAP[i] if swap else i, h if flip else g, g if flip else h)


def transform(t, swap, flip):
    return tuple(sorted(change(v, swap, flip) for v in t))


def representatives(phase, p, length):
    """First choose the smaller flavour multiset, then take its stabilizer on jets."""
    assert phase[1] == phase[2]
    for a in letters(13, length, phase, p):
        b = tuple(sorted(SWAP[i] for i in a))
        if a > b:
            continue
        sym = tuple(product(range(1 + int(a == b)), range(2)))
        yield [t for t in jets(a, p) if all(t <= transform(t, x, y) for x, y in sym)]


def groups(phase, sign, p, length):
    total = 0
    for ts in representatives(phase, p, length):
        vs = set()
        for t in ts:
            for v in words(t):
                w, e = projection(v, p, sign)
                if e:
                    vs.add(w)
            clear()
        total += len(vs)
        yield sorted(vs)
        clear()
    assert total == count(phase, sign, p, length, 12), (total, p, length)


@cache
def term(k, tr, swap, dot):
    """Trace of the symmetry around one permutation cycle, with the exterior sign."""
    out = Counter()
    for i in range(8):
        if swap and k % 2 and i in (1, 2, 4, 5):
            continue
        sign = (-1) ** ((k - 1) * ferm[i] + k * tr * (i >= 6))
        r = deg[i]
        c = [0] * 3
        if i < 6:
            if swap and i % 3:
                c[1] = c[2] = r * k // 2
            else:
                c[i % 3] = r * k
        for g, h in product(range(7), repeat=2):
            if dot and k % 2 and g != h:
                continue
            if i == 7 and g + h == 0:
                continue
            a, b = (k * g, k * h) if not dot else (k * (g + h) // 2,) * 2
            if max(a, b) <= 3 and 2 * k * r + 3 * (a + b) <= 26:
                out[k * r, a, b, tuple(x % 3 for x in c)] += sign
    return out


@cache
def char(y, tr, swap, dot):
    if not y:
        return {(0, 0, 0, (0, 0, 0)): 1}
    a = char(y[1:], tr, swap, dot)
    z = term(y[0], tr, swap, dot)
    ans = Counter()
    for (r, g, h, u), x in a.items():
        for (s, i, j, v), w in z.items():
            if g + i <= 3 and h + j <= 3 and 2 * (r + s) + 3 * (g + h + i + j) <= 26:
                ans[
                    r + s,
                    g + i,
                    h + j,
                    tuple((a + b) % 3 for a, b in zip(u, v, strict=True)),
                ] += x * w
    return ans


@cache
def count(phase, sign, p, length, n, *, slots=13, conjugation=-1):
    """sign=None suppresses the flavour projection in the lower-product test."""
    r = Fraction(0)
    order = 4 if sign is None else 8
    for y in partitions(length, length):
        for t, s, d in product(range(2), range(order // 4), range(2)):
            value = char(y, t, s, d).get((slots - 3 * p, p, p, phase), 0)
            if value:
                r += Fraction(
                    value
                    * (sign if s else 1)
                    * conjugation**t
                    * (-1) ** (p * d)
                    * colour(y, n, t),
                    order * centralizer(y),
                )
    assert r.denominator == 1
    return int(r)


@cache
def ways(t, cycles, swap, flip):
    """Trace on words of specified multiset, including permutation signs of odd letters."""
    if not cycles:
        return int(not t)
    k = cycles[0]
    values = Counter(t)
    z = 0
    for v in values:
        w = change(v, swap, flip)
        if k % 2 and v != w:
            continue
        used = Counter((v,) * ((k + 1) // 2) + (w,) * (k // 2))
        if used <= values:
            rest = tuple(sorted((values - used).elements()))
            z += (-1) ** ((k - 1) * ferm[v[0]]) * ways(rest, cycles[1:], swap, flip)
    return z


def missing(t, p, sign):
    length = len(t)
    gauge = sum(i >= 6 for i, _, _ in t)
    fixed = [(x, y) for x, y in product(range(2), repeat=2) if transform(t, x, y) == t]
    dim = Fraction(0)
    for r in partitions(length, length):
        a = sum(sign**x * (-1) ** (p * y) * ways(t, r, x, y) for x, y in fixed)
        if a:
            b = sum(
                (-1) ** (f * (gauge + 1)) * (colour(r, length, f) - colour(r, 8, f))
                for f in range(2)
            )
            dim += Fraction(a * b, 2 * len(fixed) * centralizer(r))
    assert dim.denominator == 1 and dim >= 0
    return int(dim)


def basis(t, p, sign, d):
    """Select independent identities by a modular minor of a linear projection.

    Its rank is a lower bound over Q. Stop only at the independent character
    upper bound. All subsequent calculations use the original integer columns.
    """
    if not d:
        return
    prime, m = 65521, d + 25
    gen = Random(41)
    mapping, rows = {}, []
    for v in identities(t, 8):
        h = project_column(v, p, sign)
        if not h:
            continue
        a = [0] * m
        for w, x in h.items():
            if w not in mapping:
                mapping[w] = (gen.randrange(m), gen.randrange(1, prime))
            i, c = mapping[w]
            a[i] += c * x
        a = [x % prime for x in a]
        if nmod_mat(rows + [a], prime).rank() > len(rows):
            rows.append(a)
            yield h
        if len(rows) == d:
            break
    assert len(rows) == d, (t, d, len(rows))


def identities_at(phase, sign, p, length):
    """Separate integer coordinates for each length. No finite sampling of fields."""
    target = count(phase, sign, p, length, 12) - count(phase, sign, p, length, 8)
    ids, names = [], {}
    if target:
        for ts in representatives(phase, p, length):
            for t in ts:
                for u in basis(t, p, sign, missing(t, p, sign)):
                    ids.append(
                        {names.setdefault(k, len(names)): x for k, x in u.items()}
                    )
                clear()
            ways.cache_clear()
    assert len(ids) == target, (len(ids), target)
    return ids, names
