"""Finite-colour cycle traces, slot characters, and the terminal scalar quotient."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb, factorial, prod

from flint import fmpz_mat

LIMIT = {3: 30, 4: 28}


@cache
def partitions(n, top=None):
    if n == 0:
        return ((),)
    return tuple(
        (j,) + s
        for j in range(min(n, n if top is None else top), 0, -1)
        for s in partitions(n - j, j)
    )


def diagrams(N):
    for n in range(LIMIT[N] // 2 + 1):
        for t in partitions(n):
            if len(t) > 3 and t[3] > 2:
                continue
            if 2 * n + sum(t[3:]) <= LIMIT[N]:
                yield t


@cache
def shapes(t):
    return tuple(
        tuple(i for i in v if i)
        for v in product(*(range(x + 1) for x in t))
        if all(y <= x for x, y in zip(v, v[1:]))
    )


def configs(t, y):
    for w in partitions(sum(t) - y, len(t) - 1):
        if len(w) <= y:
            yield tuple(k + 1 for k in w[::-1])


@cache
def paths(t, tail):
    if not tail:
        return {t: 1}
    a = Counter()
    for c in combinations(range(len(t)), tail[-1]):
        u = tuple(v - int(i in c) for i, v in enumerate(t))
        if all(x >= y for x, y in zip(u, u[1:])):
            a.update(paths(tuple(x for x in u if x), tail[:-1]))
    return dict(a)


@cache
def cen(c):
    return prod(l**m * factorial(m) for l, m in Counter(c).items())


@cache
def subsets(c):
    m = Counter(c)
    return [
        (
            tuple(u for u, k in zip(m, q) for _ in range(k)),
            (-1) ** (len(c) - sum(q)) * prod(comb(v, k) for v, k in zip(m.values(), q)),
        )
        for q in product(*(range(k + 1) for k in m.values()))
    ]


@cache
def character(t, c):
    if not c:
        return int(not t)
    w = [v - i for i, v in enumerate(t)]
    total = 0
    for i, k in enumerate(w):
        b = k - c[0]
        if b < 1 - len(t) or b in w:
            continue
        d = w.copy()
        d[i] = b
        d.sort(reverse=True)
        u = tuple(x + j for j, x in enumerate(d) if x + j)
        total += (-1) ** (d.index(b) - i) * character(u, c[1:])
    return total


@cache
def endomorphisms(N, c):
    squared = tuple(
        sorted((p for r in c for p in ([r] if r % 2 else [r // 2] * 2)), reverse=True)
    )
    a = b = 0
    for s in partitions(sum(c)):
        if len(s) <= N:
            a += character(s, c) ** 2
            b += character(s, squared)
    return a, b


@cache
def ad(N, c):
    a = b = 0
    for u, m in subsets(c):
        x, y = endomorphisms(N, u)
        a += m * x
        b += m * y
    b *= (-1) ** sum(c)
    assert (a - b) % 2 == 0
    return (a + b) // 2, (a - b) // 2


@cache
def cycle_weights(N, y):
    out = Counter()
    for c in partitions(y):
        f = (-1) ** (y - len(c)) * factorial(y) // cen(c)
        for i, v in enumerate(ad(N, c)):
            for q, m in subsets(c):
                out[i, q] += m * f * v
    return {k: v for k, v in out.items() if v}


@cache
def complete(c, standard=False):
    a = [1] + [0] * 32
    for i in c:
        for j in range(i, len(a)):
            a[j] += a[j - i]
    if standard:
        for j in range(len(a) - 1, 0, -1):
            a[j] -= a[j - 1]
    return a + [0] * 32


@cache
def alternating(c):
    a = [1] + [0] * 32
    for i in c:
        for j in range(len(a) - 1, i - 1, -1):
            a[j] += (-1) ** (i - 1) * a[j - i]
    return a + [0] * 32


@cache
def transpose(t):
    return tuple(sum(k > j for k in t) for j in range(t[0])) if t else ()


def jacobi(t, a):
    if not t:
        return 1
    return int(
        fmpz_mat([[a[k - i + j] for j in range(len(t))] for i, k in enumerate(t)]).det()
    )


@cache
def trace(t, c):
    if t and t[0] > sum(c):
        return 0
    if t and t[0] < len(t):
        return jacobi(transpose(t), complete(c))
    return jacobi(t, alternating(c))


def cochains(N, t):
    out = []
    for y in range(sum(t) + 1):
        a = [0, 0]
        for (i, c), w in cycle_weights(N, y).items():
            a[i] += w * trace(t, c)
        assert all(v >= 0 and not v % factorial(y) for v in a)
        out.append([v // factorial(y) for v in a])
    return out


@cache
def top(N, t):
    if len(t) >= N:
        return 0
    d = sum(
        jacobi(t, complete(c, True)) * factorial(N) // cen(c) for c in partitions(N)
    )
    assert not d % factorial(N)
    return d // factorial(N)


@cache
def sym(s, shifted):
    w = tuple(x - 1 for x in shifted)
    n = sum(s)
    a = sum(character(s, c) * chi(c, w) * factorial(n) // cen(c) for c in partitions(n))
    assert a >= 0 and a % factorial(n) == 0
    return a // factorial(n)


@cache
def chi(c, w):
    from colour import I, J, moves

    if not c:
        return int(w == I)
    if c == (1,):
        return int(w == J)
    return sum(u * chi(c[1:], v) for v, u in moves(w, c[0]))
