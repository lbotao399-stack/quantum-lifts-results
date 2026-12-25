"""Pair the sparse pullbacks with complete invariant traces and the published R-007."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import groupby, permutations, product
from math import prod


from dual import G, clean, data, fan, incoming, mul, sign, top, tr


def labels(w):
    return tuple(z // 8 for z in w)


def expanded(p):
    # Trace words use independent labelled positions, including identical bosons.
    t = Counter()
    for w, c in p.items():
        blocks = [(i, tuple(v)) for i, v in groupby(w, key=lambda z: z // 8)]
        for parts in product(*(set(permutations(col)) for _, col in blocks)):
            s = prod(sign(v) for (i, _), v in zip(blocks, parts) if i >= 4)
            t[tuple(z % 8 for v in parts for z in v)] += s * c
    return clean(t)


@cache
def trace(word):
    a = G[word[0]]
    for i in word[1:]:
        if not any(a):
            return 0
        a = mul(a, G[i])
    return tr(a)


def evaluate(p, words):
    value = 0
    for cols, c in p.items():
        for w in words:
            z = trace(tuple(cols[i] for i in w))
            if not z:
                break
            c *= z
        else:
            value += c
    return value


def slots(words):
    flat = sum(words, ())
    indices = sorted(range(len(flat)), key=flat.__getitem__)
    order = tuple(indices.index(j) for j in range(len(flat)))
    v = 0
    partition = []
    for t in words:
        partition.append(order[v : v + len(t)])
        v += len(t)
    return tuple(partition), sign(tuple(j for j, k in zip(order, flat) if k >= 4))


def terms3():
    terms = data(
        "dot-r007-exact-input/phase34-public-q0-q1-replay.zip",
        "1f2d7e10b7e25ad5cd2f0213f577566f636e92343f25f32334a1eada58e38fa4",
        "q0-certificate/source/dmk_o330_hw.json",
        "8bee15e4f741312ca2c05e711b6aec8afcd69fe47dddf78e7671a05f5bab9f34",
    )["terms"]
    return [
        (Fraction(v), tuple(tuple(i + (i >= 3) for i in t) for t in w))
        for v, w in terms
    ]


def source(v):
    groups = {labels(w) for w in v}
    raw = terms3()
    value = 0
    assert len(raw) == 6139
    for group in sorted(groups):
        p = expanded({w: c for w, c in v.items() if labels(w) == group})
        a = 0
        n = 0
        for c, w in raw:
            if tuple(sorted(sum(w, ()))) != group:
                continue
            ww, sg = slots(w)
            n += 1
            a += sg * c * evaluate(p, ww)
        value += a
        print("Contributing trace terms and value", n, a)
    return value


def canonical(words):
    return tuple(sorted(min(w[i:] + w[:i] for i in range(len(w))) for w in words))


def layouts(n, k=2):
    if not n:
        yield ()
    for j in range(k, n + 1):
        for v in layouts(n - j, j):
            yield (j, *v)


def shuffles(seq):
    if not seq:
        yield ()
    for x in set(seq):
        rest = list(seq)
        rest.remove(x)
        for tail in shuffles(rest):
            yield (x, *tail)


def expressions():
    ans = set()
    for perm in shuffles((0, 0, 0, 1, 3, 3, 3, 3, 5)):
        for partition in layouts(9):
            w = []
            i = 0
            for n in partition:
                w.append(perm[i : i + n])
                i += n
            ans.add(canonical(tuple(w)))
    return sorted(ans)


def primitives(k):
    obs = []
    for w in k:
        assert labels(w) == (0, 0, 0, w[-1] // 8 - 4, 3, 3, 3, 3, w[-1] // 8)
    for i in range(3):
        p = expanded({w: c for w, c in k.items() if w[-1] // 8 == 4 + i})
        obs.append(p)
    words = expressions()
    print("all trace expressions", len(words), list(map(len, obs)), flush=True)
    out = Counter()

    master = Counter()
    for p in obs:
        master.update(p)
    master = clean(master)
    assert len(master) == 7133
    for w in words:
        pos, s = slots(w)
        assert s == 1
        out[w] = evaluate(master, pos)
    assert len(words) == 1130 and len(clean(out)) == 872
    res = [c + out[canonical(tuple(t[::-1] for t in w))] for w, c in out.items()]
    print(
        "Nonzero before reversal and after C=-1 projection",
        len(clean(out)),
        sum(bool(x) for x in res),
    )
    assert not any(res)


def check():
    dual = fan()
    k = incoming(dual)
    v = top(dual)
    print(
        "Nonzero coefficients on cochains, incoming primitives, source",
        len(dual),
        len(k),
        len(v),
    )
    assert (len(dual), len(k), len(v)) == (646, 441, 643)
    value = source(v)
    assert value == 67184640
    print("Sum before path factor, direct Q2 on TV", value, Fraction(-2, 3) * value)
    primitives(k)
