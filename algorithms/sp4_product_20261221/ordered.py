"""All forward pairs on the entire rational identity basis by oriented trace cuts."""

from collections import Counter
from functools import cache
from itertools import product
import packed_rank as packed
from sp3_verify import canonical_literal as canonical
from fractions import Fraction as Q


def inversions(p):
    return sum(x > y for j, y in enumerate(p) for x in p[:j])


@cache
def terms(u, v):
    if len(set(u).union(v)) != 3:
        return ()
    terms = []
    for flags in product(range(2), repeat=3):
        a = tuple(i for i in range(3) if not flags[i])
        b = tuple(i for i in range(3) if flags[i])
        if not set(a) <= set(u) or not set(b) <= set(v):
            continue
        x = tuple(i for i in u if i not in a)
        y = tuple(i for i in v if i not in b)
        indices = (
            [i + 3 * f for i, f in enumerate(flags)] + list(x) + [i + 3 for i in y]
        )
        power = (
            len(u)
            + len(v)
            + (len(u) + 1) * len(v)
            + len(b)
            + inversions(indices)
            + (len(x) + 1) * len(y)
        )
        for t in (0, 1):
            terms.append(((-1) ** (power + t), (1 - t, t, x), (t, 1 - t, y)))
    return tuple(terms)


def parity(t):
    return (1 + len(t[2])) % 2


@cache
def cuts(lengths, i, j):
    base = []
    u = 0
    for k in lengths:
        base.append(tuple(range(u, u + k)))
        u += k
    a = next(h for h in base if i in h)
    b = next(h for h in base if j in h)
    others = tuple(h for h in base if h not in (a, b))
    results = Counter()
    for x, y in product(range(2), repeat=2):
        mid = a.index(i) + x
        end = b.index(j) + y
        sign = (-1) ** (x + y)
        if a == b:
            p = a[mid:end]
            q = a[end:] + a[:mid]
            results[others + tuple(h for h in (p, q) if h)] += sign * 8 ** (
                int(not p) + int(not q)
            )
            results[others + (q + p[::-1],)] += sign * (-1) ** len(p)
        else:
            p = a[mid:] + a[:mid]
            q = b[end:] + b[:end]
            results[others + (p + q,)] += sign
            results[others + (p + q[::-1],)] -= sign * (-1) ** len(b)
    return [
        (w, s, tuple(sorted(map(len, w))))
        for w, s in results.items()
        if s and all(len(t) > 1 for t in w)
    ]


def evaluate(w, h, shapes):
    ls = tuple(map(len, w))
    l = list(sum(w, ()))
    odd = [parity(t) for t in l]
    ans = 0
    for i, x in enumerate(l):
        for j in range(i + 1, len(l)):
            y = l[j]
            if len(x[2]) + len(y[2]) < 3:
                continue
            rt = terms(x[2], y[2])
            if not rt:
                continue
            left = odd[i] * sum(odd[:i]) + odd[j] * (sum(odd[:j]) - odd[i])
            ref = [i, j] + [k for k in range(len(l)) if k not in (i, j)]
            order = {k: r for r, k in enumerate(ref)}
            for power, u, v in rt:
                l[i], l[j] = u, v
                types = odd.copy()
                types[i], types[j] = parity(u), parity(v)
                for word, n, shape in cuts(ls, i, j):
                    if shape not in shapes:
                        continue
                    row = tuple(tuple(l[k] for k in t) for t in word)
                    s, p = canonical(row)
                    if not s or p not in h:
                        continue
                    labels = [order[k] for t in word for k in t if types[k]]
                    ans += h[p] * power * n * s * (-1) ** (left + inversions(labels))
                l[i], l[j] = x, y
    return Q(ans, 2)


def compare(support, h, dual):
    import q1_sp

    for x, y in product(packed.SUBSETS, repeat=2):
        assert sorted(terms(x, y)) == sorted(q1_sp.pair_rule(x, y))
    shapes = {tuple(sorted(map(len, w))) for w in h}
    total = 0
    for t in sorted(support):
        n = evaluate(packed.decode_word(t), h, shapes)
        assert n == dual.get(t, 0), (t, n, dual.get(t, 0))
        total += bool(n)
    assert (len(support), total) == (60539, 2542)
    print("direct and inverse agreement", len(support), total)
