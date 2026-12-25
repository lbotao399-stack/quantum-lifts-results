"""The three trace contractions in traceless matrix coordinates."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, product
import gzip
import json

from dual import G, DUAL, add, eps, inner, clean, collapse
from cartesian import read  # noqa: E402


def bilinear(i, dual):
    g = DUAL if dual else G
    j, k = (i + 1) % 3, (i + 2) % 3
    pairs = {}
    for x, y in product(range(8), repeat=2):
        h = inner(g[x], g[y])
        # The commutators in the direct term discard central parts. Here
        # the inverse form itself is needed, including the Cartan subtraction.
        if dual and min(x, y) >= 6:
            h -= Fraction(1, 3)
        if not h:
            continue
        pairs[8 * i + x, 24 + y] = -h
        pairs[8 * (4 + j) + x, 8 * (4 + k) + y] = -h
    return pairs


D = [bilinear(i, False) for i in range(3)]
DELTA = [bilinear(i, True) for i in range(3)]


def apply(p, op, *args):
    out = Counter()
    for w, c in p.items():
        for u, v in op(w, *args).items():
            out[u] += c * v
    return clean(out)


def times(w, j):
    out = Counter()
    for p, c in D[j].items():
        add(out, p + w, c)
    return clean(out)


def delta(w, i):
    out = Counter()
    for (x, y), c in DELTA[i].items():
        if x not in w or y not in w:
            continue
        remaining = list(w)
        if x >= 32:
            # Left derivatives, rightmost first.
            c *= (-1) ** (
                remaining.index(y)
                + remaining.index(x)
                - int(remaining.index(y) < remaining.index(x))
            )
        else:
            c *= w.count(x) * w.count(y)
        remaining.remove(x)
        remaining.remove(y)
        out[tuple(remaining)] += c
    return clean(out)


splits = [[] for _ in range(56)]
for x, y in combinations_with_replacement(range(56), 2):
    for z, c in collapse(x, y):
        splits[z].append((x, y, c))


@cache
def tree(w):
    out = Counter()
    s = 1
    for i, z in enumerate(w):
        for x, y, c in splits[z]:
            add(out, w[:i] + (x, y) + w[i + 1 :], s * c)
        if z >= 32:
            s = -s
    return clean(out)


def translate(w, i):
    out = Counter()
    s = 1
    for position, x in enumerate(w):
        j, c = divmod(x, 8)
        if j < 3 and j != i:
            k = 3 - j - i
            add(
                out,
                w[:position] + (8 * (4 + k) + c,) + w[position + 1 :],
                s * eps(j, i, k),
            )
        if j == 4 + i:
            add(out, w[:position] + (24 + c,) + w[position + 1 :], -s)
        if j >= 4:
            s = -s
    return clean(out)


def flavour(w, j, i):
    if not w:
        return {}
    a, x = divmod(w[0], 8)
    d = Counter()
    if i == j and a >= 3:
        d[w] += 1
    if a == i:
        d[(8 * j + x,)] += 1
    if a == 4 + j:
        d[(8 * (4 + i) + x,)] -= 1
    return clean(d)


def identities():
    n = m = 0
    for i in range(3):
        g = times((), i)
        assert not apply(g, tree)
        for j in range(3):
            assert not apply(g, translate, j)
        for h in range(3):
            for w in combinations_with_replacement(range(56), h):
                if h == 2 and w[0] == w[1] and w[0] >= 32:
                    continue
                assert apply(tree(w), delta, i) == apply(delta(w, i), tree)
                n += 1
                if h >= 2:
                    continue
                for j in range(3):
                    d = Counter(apply(times(w, j), delta, i))
                    d.subtract(apply(delta(w, i), times, j))
                    assert clean(d) == flavour(w, j, i), (
                        w,
                        j,
                        i,
                        clean(d),
                        flavour(w, j, i),
                    )
                    m += 1
    print(
        "Tree and trace contractions through pairs, graviton commutators through letters",
        n,
        m,
    )


def window():
    rows = json.loads(
        gzip.decompress(
            read(
                "algorithms/su3_window_20261221/level36/data/su3-36.json.gz",
                "b20545cc0a76850de5853b7a0cfe73e732172ce720a388e15c1deb985438ce98",
            )
        )
    )

    def negative(r, y):
        return r["C"][y][1] - r["rank_by_sign"][y - 1][1] - r["rank_by_sign"][y][1]

    small = [r for r in rows if sum(r["t"]) == 14 and len(r["t"]) <= 3]
    assert len(small) == 24 and all(negative(r, 8) == 0 for r in small)
    for top in ([7, 4, 4], [8, 5, 5]):
        assert negative(next(r for r in rows if r["t"] == top), 10) == 1
    print(
        "Signed table at length eight, undotted diagrams checked, nonzero negative copies",
        len(small),
        0,
    )


def check():
    identities()
    window()
