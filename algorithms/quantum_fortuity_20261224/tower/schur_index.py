"""The refined Schur integral at the doubled rectangle; exact integer characters."""

from collections import Counter
from functools import cache
from itertools import permutations, product, combinations
from math import prod, comb


def fold(w):
    return tuple(sorted(map(abs, w), reverse=True))


def sift(t):
    return {k: v for k, v in t.items() if v}


def times(u, v):
    return tuple(x + y for x, y in zip(u, v, strict=True))


def flavour(m, h, p=2):
    rho = tuple(range(m, 0, -1))
    c = Counter()
    for w in permutations(rho):
        sign = (-1) ** sum(x < y for i, x in enumerate(w) for y in w[i + 1 :])
        for s in product((-1, 1), repeat=m):
            ins = fold(tuple(p + x - y * f for x, y, f in zip(rho, w, s, strict=True)))
            if sum(ins) <= 2 * h:
                c[ins] += sign * prod(s)
    return sift(c)


def convolve(a, b, limit):
    # basis entries (twice the additional weight, sizes of symmetric powers).
    t = Counter()
    for (d, u), x in a.items():
        for (e, v), y in b.items():
            if d + e <= limit:
                t[d + e, tuple(sorted(u + v))] += x * y
    return sift(t)


@cache
def pair(weight, extra):
    # Positive and negative half-hyper letters in one torus direction.
    # Power j of the derivative costs an additional 2j in twice-weight.
    ans = Counter()

    def first(n, d, j):
        if j == 0:
            if n >= 0:
                yield 0, (n,) if n else ()
            return
        for k in range(min(n, d // (2 * j)) + 1):
            for u, v in first(n - k, d - 2 * j * k, j - 1):
                yield u + 2 * j * k, v + ((k,) if k else ())

    for r in range(extra // 2 + 1):
        for u, a in first(weight + r, extra - 2 * r, extra // 2):
            for v, b in first(r, extra - 2 * r - u, extra // 2):
                ans[2 * r + u + v, tuple(sorted(a + b))] += 1
    return ans


def hyper(m, h, p=2):
    result = Counter()
    for w, c in flavour(m, h, p).items():
        d = 2 * h - sum(w)
        terms = {(0, ()): 1}
        for t in w:
            terms = convolve(terms, pair(t, d), d)
        for (z, parts), u in terms.items():
            result[d - z, parts] += c * u
    return sift(result)


def gauge(n):
    rank = n // 2
    return [
        tuple(s * int(i == j) for j in range(rank))
        for i in range(rank)
        for s in (1, -1)
    ] + [(0,) * rank] * (n % 2)


def denominator(n):
    # Doubled rho for type B or D, shifted by itself.
    rank = n // 2
    rho = tuple(n - 2 - 2 * i for i in range(rank))
    for p in permutations(rho):
        sign = (-1) ** sum(x < y for i, x in enumerate(p) for y in p[i + 1 :])
        for s in product((-1, 1), repeat=rank):
            if n % 2 == 0 and prod(s) < 0:
                continue
            yield (
                tuple((x - y * f) // 2 for x, y, f in zip(rho, p, s, strict=True)),
                sign * prod(s),
            )


def vector_integral(n, limit, cap):
    # Signed exterior powers of the two Schur gauginos with derivatives.
    weights = gauge(n)
    adj = [times(x, y) for x, y in combinations(weights, 2)]
    assert len(adj) == comb(n, 2)
    out = [Counter() for _ in range(limit + 1)]
    out[0][(0,) * (n // 2)] = 1
    for j in range(1, limit + 1):
        for a in adj * 2:
            for d in range(limit, j - 1, -1):
                for u, x in out[d - j].items():
                    out[d][times(a, u)] -= x
    # Every remaining integrand is invariant under all sign changes, also for D.
    den = list(denominator(n))
    reduced = [Counter() for _ in out]
    for d, terms in enumerate(out):
        for u, x in terms.items():
            if not x:
                continue
            for v, sign in den:
                w = fold(times(u, v))
                if sum(w) <= cap - 2 * d:
                    reduced[d][w] += x * sign
    return [sift(t) for t in reduced]


@cache
def symmetric(n, d):
    s = [Counter() for _ in range(d + 1)]
    s[0][(0,) * (n // 2)] = 1
    for x in gauge(n):
        for i in range(1, d + 1):
            for w, c in s[i - 1].items():
                s[i][times(w, x)] += c
    assert sum(s[d].values()) == comb(n + d - 1, d)
    return s[d]


@cache
def mult(n, parts, w):
    if not parts:
        return int(not any(w))
    if sum(parts) < sum(w) or (n % 2 == 0 and (sum(parts) - sum(w)) % 2):
        return 0
    if len(parts) == 1:
        return symmetric(n, parts[0]).get(w, 0)
    return sum(
        c * mult(n, parts[1:], fold(times(w, v)))
        for v, c in symmetric(n, parts[0]).items()
    )


def index(m):
    # h=m+3, p=2, so the excess twice-weight is at most six.
    h = m + 3
    n = m + 2
    q = hyper(m, h)
    vec = vector_integral(n, 3, 2 * h)
    value = Counter()
    for (d, parts), r in q.items():
        assert d % 2 == 0 and d <= 6
        value[d // 2] += r * sum(c * mult(n, parts, w) for w, c in vec[d // 2].items())
    print(
        "SO",
        n,
        "weight",
        h,
        "signed contributions by total vector weight",
        tuple(value[j] for j in range(4)),
        "sum",
        sum(value.values()),
        flush=True,
    )
    mult.cache_clear()
    return sum(value.values())


def check():
    indices = {m + 2: index(m) for m in (3, 4, 5)}
    assert indices == {5: 10, 6: 10, 7: 10}
    return indices
