"""The pure two-pair part after taking the coefficient of five yy openings."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement
from math import comb
from bar import (
    pol,
    h,
    lists,
    parity,
    dual_selection,
    groups,
    uncode,
    first,
    operator,
    coupled,
    check_circles,
)
from words import sign
from cycles import parts, diff, combine, solve, strs

Dbl = [2, 4, 8]
inds = {t: i for i, t in enumerate(combinations_with_replacement(Dbl, 2))}


# one spin coordinate for each quadratic pair, each occurring 0..5 times
def pack(step, a, b):
    return 1 << (3 * (step * 6 + inds[tuple(sorted((a, b)))]))


def unpack(k):
    return tuple(
        (step, a, b)
        for step in range(3)
        for (a, b), i in inds.items()
        for _ in range(k // pack(step, a, b) % 8)
    )


@cache
def raw(k, w):
    if k == "L":
        if 1 in w or len(w) % 2:
            return ()
        a, b = 0, 0
        for i in range(0, len(w), 2):
            a += pack(2, w[i], w[i + 1])
            b += pack(2, w[i - 1], w[i])
        return ((a, 1), (b, 1))
    z = Counter()

    # A has two x ends and B has x and y. Each internal cut puts yy.
    def put(q, left, right, i, s):
        if not q:
            return
        if q[0] == 1 and left == 0:
            if len(q) == 1:
                if right:
                    z[i] += s
            else:
                put(q[1:], 1, right, i, s)
        if q[-1] == 1 and right == 0 and len(q) >= 2:
            # rightmost single after one or more pairs, require no other singles
            if len(q) == 2 and q[0] == 1 and left == 0:
                z[i] -= s
            elif len(q) % 2 and 1 not in q[:-1]:
                put(q[:-1], left, 1, i, -s)
        if 1 in q or len(q) % 2:
            return
        for j in range(0, len(q), 2):
            i += pack(
                (left if j == 0 else 1) + (right if j + 2 == len(q) else 1),
                q[j],
                q[j + 1],
            )
        z[i] += s

    put(w, 0, int(k == "B"), 0, 1)
    return tuple((i, c) for i, c in z.items() if c)


def scale(q, a):
    return tuple((i, c * a) for i, c in q if a * c)


def cat(*v):
    z = Counter()
    for a in v:
        for i, c in a:
            z[i] += c
    return tuple((i, c) for i, c in z.items() if c)


def mul(*args):
    v = ((0, 1),)
    for y in args:
        if not y:
            return ()
        if len(y) == 1:
            w, d = y[0]
            v = tuple((i + w, c * d) for i, c in v)
        else:
            v = cat(*[tuple((i + w, c * d) for i, c in v) for w, d in y])
    return v


@cache
def sym(k, t):
    o = pol(t)
    return scale(cat(*(raw(k, v) for v in o)), F(1, len(o)))


@cache
def S(k, t):
    return sym(k, tuple(sorted(t)))


@cache
def ps(s):
    return mul(
        *(
            S(t, tuple(1 << i for i, n in enumerate(parts(x)) for j in range(n)))
            for t, x in s
        )
    )


@cache
def act(k, u):
    # mean zero homotopy
    if k == "L":
        return ()
    a, t, step = h(u)
    return cat(
        *(scale(raw(k, w), F(c, 2)) for w, c in a.items()),
        scale(S(k, lists(u)), F(-t, 2)),
    )


@cache
def other(k, u):
    # product contraction in both orders
    return scale(cat(raw(k, u), S(k, u)), F(1, 2))


@cache
def wh(v):
    (r,) = [i for i, (_, u) in enumerate(v) if any(parity(b) for b in u)]
    k, u = v[r]
    others = mul(*(other(a, b) for j, (a, b) in enumerate(v) if j != r))
    return scale(
        mul(act(k, u), others), sign(sum(a == "B" for a, _ in v[:r]) * int(k != "B"))
    )


@cache
def active(a, b):
    z, g = dual_selection(a, b)
    return cat(*(scale(wh(w), F(c, g)) for w, c in z.items()))


def extend(z, v, a, b):
    if not a or not b or not v:
        return
    for i, c in a:
        for j, g in b:
            z[i + j] += v * c * g


def hyper(X):
    z = Counter()
    for (a, b, others), v in groups(X).items():
        p = ps(tuple(sorted(map(uncode, others))))
        if p:
            extend(z, v, p, active(a, b))
    return z


@cache
def hypers(w):
    z = []
    p = 0
    for i in range(1, len(w)):
        p += parity(w[i - 1])
        a, b = w[:i], w[i:]
        # cut inserts odd endpoint at left of right word on second term.
        z.append(scale(wh((("B", a), ("A", b))), sign(p)))
        z.append(scale(wh((("A", a), ("B", b[::-1]))), sign(len(b) + 1)))
    return cat(*z)


@cache
def delta(s):
    return cat(*(scale(ps(t), v) for t, v in diff({s: 1}, "delta").items()))


def second(Y):
    z = Counter()
    for (s, u), c in Y.items():
        o = tuple(sorted(map(uncode, s)))
        p = ps(o)
        if p:
            extend(z, c, p, hypers(u))
        f = delta(o)
        if f:
            extend(z, -c, f, act("A", u))
    return z


def final(X):
    z = Counter()
    for w, c in X.items():
        for i, d in ps(w):
            z[i] += c * d
    return z


def project(r):
    # Reynolds projector on five binary forms.
    z = Counter()
    for k, c in r.items():
        if not c:
            continue
        items = unpack(k)
        assert len(items) == 5 and sum(step for step, a, b in items) == 5, (items, c)
        d = {(0, 0, 0): 1}
        for step, a, b in items:
            e = Counter()
            for j in range(3 - step):
                for h0 in range(step + 1):
                    for (s, t, i), u in d.items():
                        e[s + j, t + h0, i + pack(step + j - h0, a, b)] += (
                            u * comb(2 - step, j) * comb(step, h0)
                        )
            d = e
        for (i, j, u), v in d.items():
            if i == j:
                z[u] += c * F(v * sign(i), 6 * comb(5, i))
    return {k: c for k, c in z.items() if c}


def rise(r, j):
    z = Counter()
    for k, c in r.items():
        for p, a, b in unpack(k):
            v = k - pack(p, a, b)
            if a == j:
                z[v + pack(p, j // 2, b)] += c
            if b == j:
                z[v + pack(p, a, j // 2)] += c
    return {k: c for k, c in z.items() if c}


def image(V):
    X = list(strs(V))
    print("open input", len(V), flush=True)
    y = first(X)
    z, c = operator(X)
    check_circles(c)
    g = coupled(y)
    v = combine([z, g], [1, 1])
    x = solve(v)
    # mu H = qX + delta H0, delta H + delta x is zero modulo U.
    # The three contributions to T(H+x) have the same sign.
    val = project(combine([hyper(X), second(y), final(x)], [1, 1, 1]))
    assert not rise(val, 4) and not rise(val, 8)
    return val
