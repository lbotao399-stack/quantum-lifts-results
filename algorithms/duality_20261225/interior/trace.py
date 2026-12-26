"""Gauge integral from roots and free letters. No cohomology or Taylor data."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import factorial


def cycles(n, lo=1):
    yield ()
    for k in range(lo, n + 1):
        for a in cycles(n - k, k):
            yield (k,) + a


@cache
def fold(kind, v):
    sign = 1
    if kind != "A":
        if 0 in v:
            return None, 0
        sign = (-1) ** sum(i < 0 for i in v)
        v = tuple(map(abs, v))
    if len(set(v)) != len(v):
        return None, 0
    for i, j in combinations(v, 2):
        if i < j:
            sign = -sign
    return tuple(sorted(v, reverse=True)), sign


def measure(group, n):
    """Doubled weights. The two disconnected integrals use y_i=t_i^2."""
    twist = group == "T"
    kind = group if not twist else ("C" if n % 2 else "B")
    r = n if not twist else n // 2
    rho = tuple(2 * (r - i) - int(kind == "B") for i in range(r))
    if kind == "A":
        rho = tuple(k - r - 1 for k in rho)

    @cache
    def weights(k):
        terms = []

        def append(a, c=1):
            terms.append((tuple(2 * a.get(i, 0) for i in range(r)), c))

        if twist:
            append({}, r + (-1) ** k * (n - 1 - r))
            for i in range(r):
                for u in (1, -1):
                    append({i: u * k}, (-1) ** (k * (n % 2)))
                    if n % 2 and not k % 2:
                        append({i: u * (k // 2)}, 2)
            if not k % 2:
                for i, j in combinations(range(r), 2):
                    for x, y in product((k // 2, -k // 2), repeat=2):
                        append({i: x, j: y}, 2)
        else:
            append({}, r - int(kind == "A"))
            for i, j in combinations(range(r), 2):
                for u, v in product((k, -k), repeat=2):
                    if kind != "A" or u + v == 0:
                        append({i: u, j: v})
            if kind != "A":
                for i in range(r):
                    for u in (k, -k):
                        append({i: u * (1 + (kind == "C"))})
        return terms

    @cache
    def step(s, k):
        out = Counter()
        for u, m in weights(k):
            z, sign = fold(kind, tuple(i + j for i, j in zip(s, u)))
            if sign:
                out[z] += sign * m
        return tuple((v, c) for v, c in out.items() if c)

    @cache
    def expand(a):
        if not a:
            return {rho: 1}
        out = Counter()
        for s, x in expand(a[:-1]).items():
            for t, m in step(s, a[-1]):
                out[t] += x * m
        return {v: c for v, c in out.items() if c}

    def inner(a, b):
        # The class functions in each half are real, also for type A.
        u, v = expand(tuple(sorted(a))), expand(tuple(sorted(b)))
        if len(u) > len(v):
            u, v = v, u
        return sum(x * v.get(s, 0) for s, x in u.items())

    def integral(a):
        left = []
        right = []
        for k in reversed(a):
            (left if sum(left) <= sum(right) else right).append(k)
        return inner(left, right)

    def clear():
        fold.cache_clear()
        step.cache_clear()
        weights.cache_clear()
        expand.cache_clear()

    return integral, inner, clear


def colour(group, n, cap):
    integral, inner, clear = measure(group, n)
    result = {}
    for a in cycles(cap // 2):
        value = integral(a)
        if sum(a) <= 12:
            assert value == inner(a[::2], a[1::2])
        result[a] = value
    assert result[()] == result[1, 1] == 1 and not result[1,]
    clear()
    return result


# The total degree sits above the four weight digits. No digit can reach 64.
B = 128
LEVEL = B**4


def pack(x, y, z, r):
    return (x + y + z) * LEVEL + x * B**3 + y * B**2 + z * B + r


def unpack(w):
    j, x = divmod(w + B // 2, LEVEL)
    x, u = divmod(x, B**3)
    y, u = divmod(u, B**2)
    z, r = divmod(u, B)
    assert x + y + z == j
    return j, x, y, z, r - B // 2


@cache
def single(cap, k):
    out = Counter({0: 1})
    for t in range(cap // (3 * k) + 1):
        for x, y, z in product((0, 2), repeat=3):
            if k * (x + y + z + 3 * t) > cap:
                continue
            for r in range(-t, t + 1, 2):
                w = k * pack(x + t, y + t, z + t, r)
                out[w] -= (-1) ** ((x + y + z) // 2)
    assert not out[0]
    return sorted((x, v) for x, v in out.items() if v)


def multiply(h, l, cap):
    out = {}
    end = (cap + 1) * LEVEL
    for m, v in h.items():
        for a, b in l:
            u = m + a
            if u >= end:
                break
            out[u] = out.get(u, 0) + v * b
    return {m: v for m, v in out.items() if v}


def trace(groups, cap):
    n = cap // 2
    den = factorial(n)
    data = [colour(g, r, cap) for g, r in groups]
    indices = [{} for _ in groups]

    def visit(a, room, h, order):
        assert den % order == 0
        for cols, ans in zip(data, indices):
            k = cols[a] * (den // order)
            if k:
                for w, t in h.items():
                    ans[w] = ans.get(w, 0) + k * t
        for i in range(a[-1] if a else 1, room + 1):
            factors = single(cap, i)
            visit(
                a + (i,),
                room - i,
                multiply(h, factors, cap),
                order * i * (a.count(i) + 1),
            )

    visit((), n, {0: 1}, 1)
    answer = []
    for I in indices:
        assert all(t % den == 0 for t in I.values())
        answer.append({unpack(w): t // den for w, t in I.items() if t})
    return answer
