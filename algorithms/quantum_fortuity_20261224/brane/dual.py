"""Pull a fixed test back through the three-colour fan, the tree and translations."""

import sys
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, permutations, product
from math import comb, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "closure"))
from cartesian import clean, data as data, eps, sign  # noqa: E402

HERE = Path(__file__).resolve().parent
COL = "12 23 31 21 32 13 H K".split()


def unit(i, j):
    return tuple(int((i, j) == (p, q)) for p in range(3) for q in range(3))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def basis(c, dual=False):
    if c < 6:
        i, j = map(int, COL[c])
        return unit(j - 1, i - 1) if dual else unit(i - 1, j - 1)
    g = unit(c - 6, c - 6)
    return g if dual else sub(g, unit(2, 2))


G = tuple(basis(i) for i in range(8))
DUAL = tuple(basis(i, True) for i in range(8))


def mul(a, b):
    return tuple(
        sum(a[3 * i + k] * b[3 * k + j] for k in range(3))
        for i in range(3)
        for j in range(3)
    )


@cache
def bracket(a, b):
    return sub(mul(a, b), mul(b, a))


def tr(a):
    return a[0] + a[4] + a[8]


def inner(a, b):
    return sum(a[3 * i + j] * b[3 * j + i] for i in range(3) for j in range(3))


@cache
def colour(d, e, cols):
    # Polarized R_X^3, where R_X(A) = [A,X], endpoints kept in this order.
    total = 0
    for p in permutations(cols):
        v = G[d]
        for x in p:
            v = bracket(v, DUAL[x])
        total += inner(v, G[e])
    return total


def add(out, w, val):
    odds = tuple(x for x in w if x >= 32)
    if len(odds) == len(set(odds)):
        out[tuple(sorted(w))] += val * sign(odds)


def fan():
    # The species numbers are phi_1,phi_2,phi_3,b,psi_1,psi_2,psi_3 in that order.
    blocks = {
        "2": ((6,) * 4 + (23,), (3, 3), ((1, 3, 3), (3, 4, 6))),
        "23": ((6,) * 5, (3, 4), ((3, 3, 4),)),
        "123": ((6,) * 4, (1, 2, 3), ((3, 3, 3),)),
    }
    out = Counter()
    counts = Counter()
    for row in (HERE / "terms.txt").read_text().splitlines():
        c, h, *args = row.split()
        d, e, *tests = map(COL.index, args)
        counts[h] += 1
        scalars, fields, active = blocks[h]
        tail = scalars + tuple(8 * i + k for i, k in zip(fields, tests, strict=True))
        assert tuple(sorted(tail)) == tail and d < e
        for triple in active:
            for xyz in product(range(8), repeat=3):
                used = tuple(8 * i + k for i, k in zip(triple, xyz))
                if tuple(sorted(used)) != used:
                    continue
                t = colour(d, e, tuple(sorted(xyz)))
                if not t:
                    continue
                # For h=2, both -theta_3 theta_1 and theta_1 theta_3 are positive
                # in increasing order. Row-dependent output signs are stripped.
                copies = prod(
                    comb(used.count(x) + tail.count(x), used.count(x))
                    for x in set(used)
                )
                add(out, used + tail, int(c) * copies * t)
    print(
        "Selected second endpoints 2,23,123", counts["2"], counts["23"], counts["123"]
    )
    return clean(out)


@cache
def collapse(x, y):
    # Transpose of psi_i -> [phi_j,phi_k], b -> sum_i [phi_i,psi_i].
    i, j = x // 8, y // 8
    if i >= 3:
        return ()
    if j < 3 and i != j:
        a = 3 - i - j
        index, sg = a + 4, eps(a, i, j)
    elif j == 4 + i:
        index, sg = 3, 1
    else:
        return ()
    m = bracket(G[x % 8], G[y % 8])
    return tuple((8 * index + k, sg * v) for k in range(8) if (v := inner(m, DUAL[k])))


def incoming(dual):
    d = Counter()
    for w, c in dual.items():
        for x, y in combinations_with_replacement(sorted(set(w)), 2):
            for z, v in collapse(x, y):
                rest = list(w)
                rest.remove(x)
                rest.remove(y)
                s = sign(tuple(k for k in (x, y, *rest) if k >= 32))
                count = rest.count(z) + 1 if z < 32 else 1
                add(d, (z, *rest), c * v * s * count)
    return clean(d)


def top(dual):
    # Each L_i has to replace psi_i by -b. The source V has no b.
    d = {w: v for w, v in dual.items() if sum(z // 8 == 3 for z in w) == 3}
    for i in (2, 1, 0):
        out = Counter()
        for w, c in d.items():
            for z in set(w):
                if z // 8 != 3:
                    continue
                rem = list(w)
                rem.remove(z)
                add(out, (8 * (4 + i) + z % 8, *rem), -c)
        d = clean(out)
    return d
