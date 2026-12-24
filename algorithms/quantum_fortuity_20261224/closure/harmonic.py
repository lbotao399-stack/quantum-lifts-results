"""The upper bound from the harmonic field-strength polynomial at a null vector.

Coordinates of each vector are +,-,3. Metric pairs + with - and 3 with 3.
The field-strength degree is stored separately. The word contains, in order,
the three scalars then the three fermions, each with three components.
"""

from collections import Counter
from functools import cache
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import gcd, lcm

from cartesian import clean, sign

DUAL = (1, 0, 2)


def lists(m, primitive):
    if primitive:
        for t in range(-1, 4):
            for p in product(range(4), repeat=3):
                if sum(p) != 6 - 2 * t:
                    continue
                ns = (m + t - 2 + p[0], t - 2 + p[1], t - 2 + p[2])
                if min(ns) >= 0:
                    yield m + t, ns, p
    else:
        for t in range(-2, 2):
            for p in product(range(4), repeat=3):
                if sum(p) != 2 - 2 * t:
                    continue
                ns = (m + t + p[0], t + p[1], t + p[2])
                if min(ns) >= 0:
                    yield m + t - 3, ns, p


def raw(m, primitive):
    for k, ns, p in lists(m, primitive):
        pools = [combinations_with_replacement(range(3), n) for n in ns] + [
            combinations(range(3), n) for n in p
        ]
        for v in product(*pools):
            if sum((1, -1, 0)[i] for z in v for i in z) == -k:
                yield k, tuple(3 * j + c for j, cols in enumerate(v) for c in cols)


def smaller(d):
    """Clear denominators, remove the integer content."""
    if not d:
        return {}
    a = lcm(*(v.denominator for v in d.values()))
    nums = {k: v.numerator * (a // v.denominator) for k, v in d.items() if v}
    g = gcd(*nums.values())
    return {k: v // g for k, v in nums.items()}


def dependencies(cols):
    """Each vanishing column supplies a distinct final input of a kernel vector."""
    rows = {}
    for name, col in cols:
        common = lcm(*(v.denominator for v in col.values()))
        x = {k: v.numerator * (common // v.denominator) for k, v in col.items() if v}
        c = {name: common}
        while x:
            key = min(x)
            if key not in rows:
                rows[key] = x, c
                break
            u, v = rows[key]
            a, b = u[key], x[key]
            g = gcd(a, b)
            a, b = a // g, b // g
            x = clean(
                {i: a * x.get(i, 0) - b * u.get(i, 0) for i in x.keys() | u.keys()}
            )
            c = clean(
                {i: a * c.get(i, 0) - b * v.get(i, 0) for i in c.keys() | v.keys()}
            )
        else:
            yield smaller(c)


def rank(ps):
    return len(ps) - sum(1 for _ in dependencies(enumerate(ps)))


def add(d, k, w, v):
    if not v:
        return
    odd = [x for x in w if x >= 9]
    if len(set(odd)) != len(odd):
        return
    d[k, tuple(sorted(w))] += v * sign(odd)


def apply(p, fn):
    out = Counter()
    for (k, w), c in p.items():
        for h, u, v in fn(k, w):
            add(out, h, u, c * v)
    return clean(out)


def replace(w, k, rule):
    for i, x in enumerate(w):
        for y, t in rule(x):
            yield k, w[:i] + (y,) + w[i + 1 :], t


def stabilizer(x):
    if x % 3 == 0:
        yield x + 2, -1
    if x % 3 == 2:
        yield x - 1, 1


def rotate(x):
    if x % 3 == 1:
        yield x + 1, -1
    if x % 3 == 2:
        yield x - 2, 1


def raise12(x):
    if x // 3 == 1:
        yield x - 3, 1
    if x // 3 == 3:
        yield x + 3, -1


def raise23(x):
    if x // 3 == 2:
        yield x - 3, 1
    if x // 3 == 4:
        yield x + 3, -1


def highest(words):
    def cols():
        for k, w in words:
            vals = Counter()
            for j, op in enumerate((stabilizer, raise12, raise23)):
                for h, u, c in replace(w, (k, j), op):
                    add(vals, h, u, c)
            yield (k, w), clean(vals)

    result = list(dependencies(cols()))
    for p in result:
        for op in (stabilizer, raise12, raise23):
            assert not apply(p, lambda k, w: replace(w, k, op))
    return result


@cache
def gradient(k, w):
    # Partial derivatives of the harmonic extension at b=(1,0,0).
    if not k:
        return ()
    p = {(k, w): 1}
    q = apply(p, lambda h, z: replace(z, h, rotate))
    r = apply(q, lambda h, z: replace(z, h, rotate))
    return (
        ((0, w, k),)
        + tuple((2, z, -v) for (h, z), v in q.items())
        + tuple((1, z, Fraction(-v, 2 * k - 1)) for (h, z), v in r.items())
    )


def cross(i):
    j = DUAL[i]
    yield (j + 1) % 3, (j + 2) % 3, 1
    yield (j + 2) % 3, (j + 1) % 3, -1


def tree(k, w):
    for i, x in enumerate(w):
        if x < 9:
            continue
        j = x // 3 - 3
        for c, d, t in cross(x % 3):
            yield (
                k,
                w[:i] + (3 * ((j + 1) % 3) + c, 3 * ((j + 2) % 3) + d) + w[i + 1 :],
                t * (-1) ** sum(z >= 9 for z in w[:i]),
            )
    for pt, u, v in gradient(k, w):
        for i in range(3):
            for c, d, t in cross(pt):
                yield k - 1, (3 * i + c, 9 + 3 * i + d) + u, t * v


def contract(k, w, j):
    for pt, u, v in gradient(k, w):
        x = DUAL[pt] + 9 + 3 * j
        if x not in u:
            continue
        s = u.index(x)
        yield k - 1, u[:s] + u[s + 1 :], v * (-1) ** sum(t >= 9 for t in u[:s])


def checks(p):
    out = {}
    for j in range(3):
        for (k, w), c in apply(p, lambda k, w: contract(k, w, j)).items():
            out[j, k, w] = c
    for (k, w), c in apply(p, tree).items():
        out[3, k, w] = c
    return out


def image(p):
    z = apply(p, tree)
    for j in (2, 1, 0):
        z = apply(z, lambda k, w: contract(k, w, j))
    assert not checks(z)
    return z


def check():
    m = 14
    words = list(raw(m, False))
    primitives = list(raw(m, True))
    # Independent check of the common monomial shift at two neighbouring degrees.
    for primitive, seq in ((False, words), (True, primitives)):
        assert {(k + 1, tuple(sorted(w + (1,)))) for k, w in seq} == set(
            raw(m + 1, primitive)
        )
    target = highest(words)
    domain = highest(primitives)
    joined = [checks(p) for p in target]
    b_rank = rank([{k: v for k, v in row.items() if k[0] != 3} for row in joined])
    all_rank = rank(joined)
    source_rank = rank([image(p) for p in domain])
    assert (len(words), len(target), b_rank, all_rank) == (1496, 84, 66, 76)
    assert (len(primitives), len(domain), source_rank) == (208, 29, 8)
    print(
        "Harmonic target, highest weights, three contractions rank, with tree",
        len(words),
        len(target),
        b_rank,
        all_rank,
    )
    print(
        "Harmonic primitive slot, highest weights, rank after tree and triple contraction",
        len(primitives),
        len(domain),
        source_rank,
    )
    print("Generic kernel bound and included rank", len(target) - all_rank, source_rank)


if __name__ == "__main__":
    check()
