"""Characteristic-zero odd highest-degree rows, retaining the U preimage."""

import sys, time, resource
from itertools import product
from functools import cache
from collections import Counter, defaultdict
import local

local.exchange = cache(local.exchange)
local.split = cache(local.split)
from flint import fmpq as Q, fmpq_mat as M


def rat(v):
    return Q(int(v.numerator), int(v.denominator))


def eye(n):
    z = M(n, n)
    for i in range(n):
        z[i, i] = 1
    return z


def pivot(a):
    m, r = a.rref()
    return tuple(next(j for j in range(a.ncols()) if m[i, j]) for i in range(r))


def part(a, rs, cs):
    return M(len(rs), len(cs), [a[i, j] for i in rs for j in cs])


def horizontal(s, t):
    return len(s) <= len(t) and all(
        a >= b >= c for a, b, c in zip(t, s + (0,) * len(t), t[1:] + (0,))
    )


def cuts(t, h):
    for a in product(*(range(min(h, x - y) + 1) for x, y in zip(t, t[1:] + (0,)))):
        if sum(a) == h:
            yield tuple(x - y for x, y in zip(t, a) if x > y)


def content(s, l):
    return (s[l] if l < len(s) else 0) - l


def middle(s, w):
    x = list(s) + (max(w, default=0) + 1) * [0]
    for i in w:
        x[i] += 1
    return tuple(i for i in x if i)


@cache
def paths(s, t):
    assert horizontal(s, t), (s, t)
    w = tuple(
        i for i, (a, b) in enumerate(zip(t, s + (0,) * len(t))) for _ in range(a - b)
    )
    todo = [w]
    x = {w: Q(1)}
    while todo:
        w = todo.pop()
        for i in range(len(w) - 1):
            if w[i] >= w[i + 1]:
                continue
            v = w[:i] + (w[i + 1], w[i]) + w[i + 2 :]
            r = middle(s, w[:i])
            d = content(r, w[i + 1]) - content(r, w[i])
            assert abs(d) > 1
            val = x[w] * Q(d - 1, d + 1)
            if v in x:
                assert val == x[v]
            else:
                x[v] = val
                todo.append(v)
    z = sum(x.values())
    return {w: y / z for w, y in x.items()}


@cache
def block(s, u, t, h, k):
    state = {
        v + w: f * g for v, f in paths(s, u).items() for w, g in paths(u, t).items()
    }
    for i in range(k):
        for j in range(i + h - 1, i - 1, -1):
            x = defaultdict(Q)
            for w, f in state.items():
                a, b = w[j : j + 2]
                r = middle(s, w[:j])
                d = content(r, b) - content(r, a) + int(a == b)
                x[w] += f / d
                if abs(d) > 1:
                    x[w[:j] + (b, a) + w[j + 2 :]] += f * (1 - Q(1, d))
            state = x
    z = defaultdict(Q)
    for w, f in state.items():
        z[middle(s, w[:k])] += f
    return z


@cache
def exchange(s, u, t, v, i, j):
    a, p = s
    b, r = u
    c, d = t
    e, w = v
    assert d in local.tri(r, local.spin(j)), (s, u, t, v, i, j)
    y = local.exchange(p, local.spin(i), local.spin(j), d, r).get(w, 0)
    return rat(y) * block(a, b, c, i[0], j[0])[e] if y else Q(0)


@cache
def split(s, u, t, i, j):
    a, p = s
    b, r = u
    c, d = t
    y = local.split(p, local.spin(i), local.spin(j), d, p).get(r, 0)
    return rat(y) * sum(f for w, f in paths(a, c).items() if middle(a, w[: i[0]]) == b)


def remove(w, i):
    v = list(w)
    v.remove(i)
    return tuple(v)


def add(w, i):
    return tuple(sorted(w + (i,)))


def parents(t, i):
    u, j = t
    for s in cuts(u, i[0]):
        for p in local.tri(j, local.spin(i)):
            yield s, p


def offset(d):
    z = {}
    n = 0
    for k, h in d.items():
        if h:
            z[k] = range(n, n + h)
            n += h
    return z, n


@cache
def basis(w, t):
    if t[1] > len(w):
        return 0, {}
    if not w:
        return int(t == ((), 0)), {}
    i = w[-1]
    r = w.count(i)
    q = w[:-1]
    if i == (1, "A") and len(t[0]) > 3:
        return 0, {}
    layout, n = offset({u: basis(q, u)[0] for u in parents(t, i)})
    if not n:
        return 0, {}
    a = eye(n)
    if r > 1:
        for u, x in layout.items():
            for v, y in layout.items():
                l = basis(q, u)[1]
                m = basis(q, v)[1]
                for s in l.keys() & m.keys():
                    h = exchange(s, u, t, v, i, i)
                    if h:
                        z = m[s][1] * l[s][0] * (h * (r - 1))
                        for e, k in enumerate(y):
                            for f, j in enumerate(x):
                                a[k, j] += z[e, f]
        a = a / r
        assert a * a == a
        cols = pivot(a)
        if not cols:
            return 0, {}
        rows = pivot(a.transpose())
        E = part(a, range(n), cols)
        D = part(E, rows, range(len(cols))).inv() * part(a, rows, range(n))
        assert E * D == a and D * E == eye(len(cols))
    else:
        E = D = a
    c = range(E.ncols())
    return len(c), {s: (part(E, z, c), part(D, c, z)) for s, z in layout.items()}


@cache
def pull(w, t, i):
    n, b = basis(w, t)
    if not n:
        return {}
    j = w[-1]
    if i == j:
        return b
    q = w[:-1]
    p = remove(w, i)
    out = {}
    for v in parents(t, i):
        h, r = basis(p, v)
        if not h:
            continue
        f, g = M(h, n), M(n, h)
        for u, (E, D) in b.items():
            L = pull(q, u, i)
            for s in L.keys() & r.keys():
                a = exchange(s, u, t, v, i, j)
                if a:
                    f += r[s][1] * L[s][0] * E * a
                a = exchange(s, v, t, u, j, i)
                if a:
                    g += D * L[s][1] * r[s][0] * a
        out[v] = (f, g)
    return out


def words(d, n):
    if d < n:
        return
    for a in partition(d - n):
        m = tuple((i + 1, "A") for i in a)
        left = (1, "A")
        if len(m) <= n:
            yield (left,) * (n - len(m)) + m


def partition(n, b=1):
    if n == 0:
        yield ()
    for i in range(b, n + 1):
        for a in partition(n - i, i):
            yield (i,) + a


def generators(d, n):
    for k in range(0, d - n + 1, 2):
        for p in partition(k // 2):
            for w in words(d - k, n):
                yield tuple(sorted(w + tuple((2 * j, "L") for j in p)))


@cache
def act(i, op):
    z = defaultdict(Q)
    for v, r in local.rules(i, op):
        h = rat(r)
        if len(v) == 2 and v[0][1] != "A":
            h *= local.pm(sum(map(local.spin, v)) - local.spin(i))
            v = v[::-1]
        z[v] += h
    return z


def equations(t, n, coords=False):
    d = sum(t[0])
    X, m = offset(
        {
            (w, op): basis(w, t)[0]
            for op, N in [("cut", n), ("U", n + 1)]
            for w in generators(d, N)
        }
    )
    rows = {}

    def emit(w, r, v, col, A):
        if (w, r, v) not in rows:
            rows[w, r, v] = [defaultdict(Q) for _ in range(A.nrows())]
        dest = rows[w, r, v]
        assert len(dest) == A.nrows() and len(col) == A.ncols()
        for h in range(A.nrows()):
            for j, k in enumerate(col):
                if A[h, j]:
                    dest[h][k] += A[h, j]

    for (w, op), col in X.items():
        for i in set(w):
            if not act(i, op):
                continue
            q = remove(w, i)
            b = pull(w, t, i)
            for u, z in act(i, op).items():
                h = z * w.count(i) * (-1 if op == "U" else 1)
                if not h:
                    continue
                if len(u) == 1:
                    for r, (E, D) in b.items():
                        emit(q, r, u[0], col, E * h)
                else:
                    l, j = u
                    p = add(q, l)
                    for r in parents(t, j):
                        if not basis(p, r)[0]:
                            continue
                        e = pull(p, r, l)
                        for s in b.keys() & e.keys():
                            f = h * split(s, r, t, l, j)
                            if f:
                                emit(p, r, j, col, (e[s][1] * b[s][0]) * f)
    if coords == "blocks":
        return rows, m, X
    R = [{k: v for k, v in row.items() if v} for a in rows.values() for row in a]
    if coords:
        return R, m, X
    return R, m, sum(len(a) for (w, op), a in X.items() if op == "cut")


def solve(R, m, coords=False):
    original = R
    rows = [dict(a) for a in R]
    cols = [set() for _ in range(m)]
    import heapq

    H = []
    for j, a in enumerate(rows):
        for k in a:
            cols[k].add(j)
        if a:
            heapq.heappush(H, (len(a), j))
    piv = []
    while H:
        n, j = heapq.heappop(H)
        A = rows[j]
        if not A or n != len(A):
            continue
        i = min(A, key=lambda h: len(cols[h]))
        for k in A:
            cols[k].remove(j)
        h = A.pop(i)
        a = {k: u / h for k, u in A.items()}
        rows[j] = None
        piv.append((i, a))
        for v in cols[i]:
            B = rows[v]
            z = B.pop(i)
            for k, u in a.items():
                if k not in B:
                    B[k] = -z * u
                    cols[k].add(v)
                else:
                    B[k] -= z * u
                    if not B[k]:
                        del B[k]
                        cols[k].remove(v)
            if B:
                heapq.heappush(H, (len(B), v))
        cols[i] = None
    free = [j for j, v in enumerate(cols) if v is not None]
    ans = []
    for j in free:
        X = [Q(0)] * m
        X[j] = Q(1)
        for i, a in reversed(piv):
            X[i] = -sum((X[k] * u for k, u in a.items()), Q(0))
        assert all(not sum(X[k] * u for k, u in a.items()) for a in original)
        if coords:
            ans.append(X)
    return ans if coords else len(free)


def run(s, n):
    t = (tuple(ord(x) - 64 for x in s), 0)
    R, m, h = equations(t, n)
    print(
        "equations",
        s,
        n,
        h,
        m,
        len(R),
        sum(map(len, R)),
        round(time.process_time(), 3),
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        flush=True,
    )
    dim = solve(R, m)
    print(
        "rational",
        s,
        n,
        h,
        dim,
        round(time.process_time(), 3),
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        flush=True,
    )


if __name__ == "__main__":
    for s in sys.argv[2:]:
        run(s, int(sys.argv[1]))
        pull.cache_clear()
        if resource.getrusage(resource.RUSAGE_SELF).ru_maxrss > 750000000:
            for f in (exchange, paths, block, basis, split):
                f.cache_clear()
