"""Independent Taylor calculation in full skew-tableau spaces, without a strip transfer recursion."""

from functools import cache
from itertools import permutations, product
from math import factorial

import numpy as np

from field import mul8

P = 251


def reduce(a):
    a = np.asarray(a, dtype=np.int32)
    return ((a + 125) % P - 125).astype("b")


def subtract(t, row):
    return tuple(n - (j == row) for j, n in enumerate(t) if n > (j == row))


@cache
def tableaux(s, t):
    if s == t:
        return ((),)
    if len(s) > len(t) or any(i > j for i, j in zip(s, t)):
        return ()
    return tuple(
        x + (i,)
        for i, h in enumerate(t)
        if i + 1 == len(t) or h > t[i + 1]
        for x in tableaux(s, subtract(t, i))
    )


@cache
def indices(s, t):
    return {path: i for i, path in enumerate(tableaux(s, t))}


@cache
def transposition(s, t, i):
    ids = indices(s, t)
    b = []
    for w in ids:
        u, v = w[i : i + 2]
        h = w[:i]
        d = (s[v] if v < len(s) else 0) + h.count(v) + int(u == v) - v
        d -= (s[u] if u < len(s) else 0) + h.count(u) - u
        assert d
        z = pow(d, -1, P)
        j = ids.get(h + (v, u) + w[i + 2 :], -1)
        b.append((z, 0 if abs(d) == 1 else 1 + z, j))
        assert abs(d) == 1 or j >= 0
    return np.asarray(b, np.int32).T


def permute(s, t, columns, order):
    # Fix the desired suffix from right to left. Evaluate each destination by gathering its predecessors.
    positions = list(range(len(order)))
    for j in reversed(range(len(order))):
        k = positions.index(order[j])
        for h in range(k, j):
            positions[h], positions[h + 1] = positions[h + 1], positions[h]
            a, b, u = transposition(s, t, h)
            columns = reduce(a[:, None] * columns + b[:, None] * columns[u])
    assert tuple(positions) == tuple(order)
    return columns


@cache
def projector(s, t, k):
    # Inclusion and quotient from the literal signed average, using one unit component.
    n = abs(k)
    assert n <= 3 and sum(t) - sum(s) == n
    m = len(tableaux(s, t))
    I = np.eye(m, dtype="b")
    q = np.zeros((m, m), np.int32)
    for w in permutations(range(n)):
        negative = k > 0 and sum(u > v for i, u in enumerate(w) for v in w[i + 1 :]) % 2
        q += (-1 if negative else 1) * permute(s, t, I, w).astype(np.int32)
    q = reduce(q * pow(factorial(n), -1, P)).astype(np.int32)
    j = indices(s, t)[tuple(sorted(tableaux(s, t)[0]))] if k > 0 else 0
    if k > 0:
        v = q[:, j] * pow(int(q[j, j]), -1, P) % P
        u = q[j]
    else:
        v = q[:, 0]
        u = np.ones(m, dtype=np.int32)
    assert not ((q - np.outer(v, u)) % P).any() and v @ u % P == 1
    return tuple((w, int(e), int(d)) for w, e, d in zip(tableaux(s, t), v, u))


@cache
def paths(s, t, sizes):
    if not sizes:
        return ((),) if s == t else ()
    if any(i > j for i, j in zip(s, t)) or len(s) > len(t):
        return ()
    k = sizes[-1]
    result = []

    # Remove |k| cells from t, requiring distinct rows for k>0, distinct columns otherwise.
    def walk(u, n, R, C):
        if n == 0:
            result.append(u)
            return
        for j, m in enumerate(u):
            if j + 1 < len(u) and u[j + 1] == m:
                continue
            if j < len(s) and s[j] >= m:
                continue
            if j in R if k > 0 else m in C:
                continue
            walk(subtract(u, j), n - 1, R | {j}, C | {m})

    walk(t, abs(k), set(), set())
    return tuple(r + (t,) for u in sorted(set(result)) for r in paths(s, u, sizes[:-1]))


def basis(s, t, sizes, ls):
    ids = indices(s, t)
    v = np.zeros((len(ids), len(ls)), dtype="b")
    d = np.zeros((len(ls), len(ids)), dtype="b")
    for j, path in enumerate(ls):
        f = [projector(x, y, k) for x, y, k in zip((s,) + path, path, sizes)]
        for terms in product(*f):
            w = ()
            a = b = 1
            for p, e, r in terms:
                w += p
                a = a * e % P
                b = b * r % P
            i = ids[w]
            v[i, j] = (a + 125) % P - 125
            d[j, i] = (b + 125) % P - 125
    assert np.array_equal(mul8(d, v), np.eye(len(ls), dtype="b"))
    return v, d


@cache
def angular(kind, s, T, V):
    # A selects one single and one pair. B selects two pairs. D selects three pairs.
    count = 2 if kind == "D" else 1
    active = int(kind == "A")
    spare = int(kind == "B")
    m = {"A": 4, "B": 3, "D": 2}[kind]
    left = (1,) * active + (2,) * 5
    mid = (1,) * spare + (2,) * m
    right = (1,) * (2 * active + spare) + (2,) * 4
    cut = mid + (3,) * count
    add = mid + (-2,) * count
    bottom = V[:-count]
    inner = paths(s, bottom, mid)
    inp = paths(s, T, left)
    out = paths(s, V, right)
    if not inner or not inp or not out:
        return np.zeros((len(out), len(inp)), dtype="b")
    a = tuple(
        tuple(n + k for n in bottom[:3]) + bottom[3:] for k in range(1, count + 1)
    )
    b = tuple(V[: len(bottom) + k] for k in range(1, count + 1))
    assert a[-1] == T and b[-1] == V
    L = basis(s, T, left, inp)[0]
    R = basis(s, T, cut, [r + a for r in inner])[1]
    order = (
        tuple(range(spare))
        + tuple(range(spare + 3 * count, sum(left)))
        + tuple(range(spare, spare + 3 * count))
    )
    first = mul8(R, permute(s, T, L, order))
    L = basis(s, V, add, [r + b for r in inner])[0]
    R = basis(s, V, right, out)[1]
    l = sum(mid)
    order = {"A": (l, l + 1), "B": (l, 0, l + 1), "D": (l, l + 2, l + 1, l + 3)}[
        kind
    ] + tuple(range(spare, l))
    second = mul8(R, permute(s, V, L, order))
    return mul8(second, first)


def exchange_check():
    s = (4, 4, 4)
    t = (5, 5, 5, 2)
    R = basis(s, t, (-2, 3), [((4, 4, 4, 2), t)])[1]
    L = basis(s, t, (3, -2), [((5, 5, 5), t)])[0]
    x = int(mul8(R, permute(s, t, L, (3, 4, 0, 1, 2)))[0, 0])
    assert x * 5 % 251 == 14
    return x


def reset():
    for f in (transposition, tableaux, indices):
        f.cache_clear()
