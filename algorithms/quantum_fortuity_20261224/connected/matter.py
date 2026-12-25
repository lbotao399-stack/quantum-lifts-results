"""Matter two-point lower bounds from the full symmetry-projected trace spaces."""

from functools import cache
from itertools import permutations
from itertools import product as cartesian
from math import lcm

from channel import block, split_images
from columns import level18
from contour import conjugate, nested, product, symmetric
from fierz import fierz, reduce_colour
from flint import fmpq, fmpq_mat, fmpz_mat
from joint import phase

from composites.classify import projected
from traces18 import echelon, eliminate, integral, rank


@cache
def succ(lengths):
    out = []
    for n in lengths:
        i = len(out)
        out += list(range(i + 1, i + n)) + [i]
    return tuple(out)


def countcycles(w):
    seen = set()
    k = 0
    for i in w:
        if i in seen:
            continue
        k += 1
        while i not in seen:
            seen.add(i)
            i = w[i]
    return k


@cache
def shortened(w):
    """Delete a subset of positions and keep the number of collapsed traces."""
    n = len(w)
    perms = []
    cycles = countcycles(dict(enumerate(w)))
    for mask in range(1 << n):
        ind = [i for i in range(n) if not (mask >> i) & 1]
        out = [-1] * n
        for i in ind:
            k = w[i]
            while (mask >> k) & 1:
                k = w[k]
            out[i] = k
        s = {i: out[i] for i in range(n) if out[i] >= 0}
        c0 = cycles - countcycles(s)
        perms.append((s, c0))
    return perms


@cache
def colour(a, b):
    """Traceless completeness, multiplied by 4**7, checked by a second recursion."""
    n = len(a)
    out = 0
    for mask, ((p, x), (q, y)) in enumerate(
        zip(shortened(a), shortened(b), strict=True)
    ):
        ip = {v: k for k, v in p.items()}
        c = countcycles({k: ip[h] for k, h in q.items()})
        out += (-1) ** mask.bit_count() * 4 ** (n + x + y + c - mask.bit_count())
    assert out == fierz(a, b), (a, b, out, fierz(a, b))
    return out


@cache
def match(left, right):
    """Assignments from ket to bra, signed by the two odd positions."""
    if sorted(left) != sorted(right):
        return []

    def occ(v, s):
        return tuple(i for i, e in enumerate(v) if e == s)

    u = sorted(set(left))
    ans = []
    q = [0] * len(left)
    for parts in cartesian(*[permutations(occ(left, s)) for s in u]):
        for s, d in zip(u, parts, strict=True):
            for k, h in zip(occ(right, s), d, strict=True):
                q[k] = h
        i, j = [q[k] for k, t in enumerate(right) if t >= 3]
        ans.append((tuple(q), 1 if i < j else -1))
    return ans


@cache
def info(v):
    return tuple(i for t in v for i, p, m in t), succ(tuple(map(len, v)))


def elem(v, w):
    left, a = info(v)
    right, b = info(w)
    r = [0] * len(a)
    ans = 0
    for q, s in match(left, right):
        for i, j in enumerate(b):
            r[q[i]] = q[j]
        ans += s * colour(a, tuple(r))
    return ans


def gram(r):
    G = fmpz_mat(len(r), len(r))
    for j, w in enumerate(r):
        # This is twelve times the orthogonal symmetry projector.
        z = symmetric(conjugate({w: 1}, -1))
        assert all(c.denominator == 1 for c in z.values())
        for i, v in enumerate(r):
            t = sum(int(c) * elem(v, u) for u, c in z.items())
            G[i, j] = t
    assert G == G.transpose()
    return G


def take(k, x):
    return [[v.get(i, 0) for i in k] for v in x]


def independent(cols, rel):
    out = []
    d = echelon(rel)
    for z in cols:
        if eliminate(d, integral(z)) is None:
            out.append(z)
    return out


def mat(x):
    rows = []
    for t in x:
        scale = lcm(*(a.denominator for a in t))
        rows.append([int(scale * a) for a in t])
    return fmpz_mat(rows)


def reduced(k, g, cols, rel, v, size):
    e = mat(take(k, independent(cols, rel)))
    x = mat(take(k, v))
    raw = x * g * x.transpose()
    on = e * g
    diag = on * e.transpose()
    off = on * x.transpose()
    assert e.nrows() == diag.rank() == size
    coef = diag.solve(off)
    rem = fmpq_mat(raw) - off.transpose() * coef
    # All columns in x have their original scale in this sector.
    assert all(all(q.denominator == 1 for q in z.values()) for z in v)
    assert diag * coef == fmpq_mat(off)
    y = fmpq_mat(x) - coef.transpose() * e
    assert on * y.transpose() == fmpq_mat(size, x.nrows())
    assert rem == y * g * y.transpose()
    return fmpq_mat(raw), rem


def leading_minors(v):
    return [
        fmpq_mat([[v[i, j] for i in range(d)] for j in range(d)]).det()
        for d in (1, 2, 3)
    ]


def run():
    r, m = block(1, 7)
    _, b = block(1, 6)
    u = r[0][0]
    key = [i for i, x in enumerate(u.v) if all(j < 6 for t in x for j, p, w in t)]
    w = [u.v[i] for i in key]
    bd = split_images(u, b, 0, True)
    rel = u.rel + [{i: 1} for i in range(len(u.v)) if i not in key]
    g = gram(w)
    assert len(u.v) == 241 and len(key) == 204
    assert g.rank() == len(u.v) - rank(rel) == 167
    assert (mat(take(key, rel)) * g).is_zero()
    print(
        "Gram size and rank",
        len(key),
        167,
        "colour pairs checked",
        colour.cache_info().misses,
    )
    assert colour.cache_info().misses == 14694
    for f in (shortened, reduce_colour, colour, match, info, succ):
        f.cache_clear()
    hi, safe, ext, h = level18()
    others = [u.proj(v) for v in hi + safe + ext + [h] if phase(v) == (1, 0)]
    full = projected(r, m, 0, 2)
    early = projected(r, m, 0, 1)
    v = [u.proj(product())]
    assert reduced(key, g, bd + early, rel, v, 89)[1] == fmpq_mat(1, 1)
    x, z = reduced(key, g, bd + full, rel, v, 86)
    ratio = z[0, 0] / x[0, 0]
    assert ratio == fmpq(
        1947745952828914049598140089181523477687459753600,
        19248111192314722226893614372200460682486254396461,
    )
    assert ratio * 10 > 1 and ratio * 9 < 1
    print("Squared-distance fractions of x through first and second", 0, ratio)
    raw, z = reduced(key, g, bd + others, rel, [u.proj(q) for q in nested()], 92)
    ratio = z.det() / raw.det()
    assert ratio == fmpq(
        48968240509794122868206362884380983980000000000,
        147381380489209391239204653528442381452589754461331,
    )
    assert min(leading_minors(raw)) > 0 and min(leading_minors(z)) > 0
    assert min(leading_minors(z * 91 - raw)) > 0
    assert (z * 90 - raw).det() < 0
    print("Raw and minimized Grams in common integer-cleared coordinates")
    print(raw)
    print(z)
    print("Three-column determinant ratio", ratio)
    print("All principal upper-left minors positive at 91, determinant negative at 90")
