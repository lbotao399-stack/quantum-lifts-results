"""Dual seminormal path bases, cochain frames and all classical splits."""

import os
import time
from collections import Counter, OrderedDict, defaultdict
from functools import cache, lru_cache
from itertools import combinations
from math import comb

import numpy as np

from characters import configs, paths, sym
from colour import I, P, edges, high, inv, local, step, z
from field import centre, con, dir1, eye, invf, kernel, mm, rr, zeros


# bounded prefix cache by byte count
def bounded(fn):
    cache = OrderedDict()
    used = 0

    def clear():
        nonlocal used
        used = 0
        cache.clear()

    def get(*k):
        nonlocal used
        if k in cache:
            cache.move_to_end(k)
            return cache[k][0]
        m = fn(*k)
        size = m[2].nbytes + m[3].nbytes
        while cache and used + size > 245 * 1024**2:
            a, (q, h) = cache.popitem(last=False)
            used -= h
            del q
        if size <= 245 * 1024**2:
            cache[k] = m, size
            used += size
        return m

    get.cache_clear = clear
    return get


def shift(a):
    return tuple(i + 1 for i in a)


@cache
def dim(s, a):
    if not s:
        return int(a == I)
    return sym(s, shift(a))


@cache
def drop(s, i):
    assert i in corners(s)
    return tuple(k - (i == j) for j, k in enumerate(s) if k - (i == j))


@cache
def corners(s):
    return tuple(i for i, k in enumerate(s) if i == len(s) - 1 or k > s[i + 1])


def cont(s, i):
    return s[i] - 1 - i


@cache
def pathidx(s, b):
    # s is the input shape before adding the last letter
    ans = {}
    h = 0
    for a in edges(sum(s)):
        if not high(a, b):
            continue
        m = dim(s, a)
        if not m:
            continue
        for i in range(len(high(a, b))):
            ans[a, i] = slice(h, h + m)
            h += m
    return h, ans


def pair(t, b, i, j):
    # P_{t-j} T P_{t-i} with common t-i-j
    s = drop(t, i)
    u = (
        drop(t, j) if j != i or i in corners(s) else s
    )  # j=i only possible if corner stays
    assert j in corners(s)
    p = drop(s, j)
    assert i in corners(u) and p == drop(u, i)
    return pair0(s, u, p, b, i, j)


def pair0(s, u, p, b, i, j):
    m, L = pathidx(s, b)
    n, R = pathidx(u, b)
    C = zeros(n, m)
    for (a, h), x in L.items():
        U, _, E, _ = one(s, a, j)
        for (c, g), r in U.items():
            labs, T, _ = local(c, b)
            col = labs.index((a, g, h))
            for row, (f, l, k) in enumerate(labs):
                if (f, k) not in R or not T[row, col]:
                    continue
                V, _, _, D = one(u, f, i)
                y = R[f, k]
                C[y, x] = centre(
                    C[y, x] + int(T[row, col]) * mm(D[:, V[c, l]], E[r, :])
                )
    return centre(C)


@cache
def cost(t, b, i):
    s = drop(t, i)
    return pathidx(s, b)[0]


def scale(X, f):
    return centre((int(f) % P) * con(X))


def first(t, b):
    i = min(corners(t), key=lambda x: (cost(t, b, x), -x))
    s = drop(t, i)
    if not s:
        return i, eye(1), eye(1)
    d = dim(t, b)
    n, L = pathidx(s, b)
    if n == d:
        return i, eye(n), eye(n)
    j = min(corners(s), key=lambda j: sum(pathidx(drop(s, j), a)[0] for a, h in L))
    A = pair0(s, s, drop(s, j), b, j, j)
    v = np.arange(n)
    A[v, v] = centre(A[v, v] - inv(cont(t, i) - cont(s, j)))
    E = kernel(A)
    assert E.shape == (n, d), (t, b, n, d, E.shape)
    R = kernel(A.T).T
    D = mm(invf(mm(R, E)), R)
    return i, E, D


def pathw(s, a):
    return dir1 / ("p" + "".join(chr(i + 64) for i in s) + "_%d_%d.npz" % a)


def prepare(t, b):
    n = dim(t, b)
    if not n:
        return
    p = pathw(t, b)
    if p.is_file():
        return
    # Build parents before allocating the large last-transposition matrix.
    if sum(t) > 1:
        for j in corners(t):
            s = drop(t, j)
            for a, _ in pathidx(s, b)[1]:
                prepare(s, a)
    t0 = time.time()
    i, E, D = first(t, b)
    w = {}
    for j in corners(t):
        if i == j:
            e, d = E, D
        else:
            x = inv(cont(t, i) - cont(t, j))
            e = scale(mm(pair(t, b, i, j), E), inv(1 + x))
            d = scale(mm(D, pair(t, b, j, i)), inv(1 - x))
        assert e.shape == (cost(t, b, j), n)
        assert np.array_equal(mm(d, e), eye(n)), (t, b, i, j)
        dtype = np.int8
        w["e%d" % j] = e.astype(dtype)
        w["d%d" % j] = d.astype(dtype)
    np.savez(p, **w)
    if cost(t, b, i) > 350 and os.getenv("VERBOSE"):
        print("build", t, b, n, cost(t, b, i), round(time.time() - t0, 2), flush=True)


@bounded
def one(t, b, i):
    # row index of embedding, chosen Taylor table last box
    prepare(t, b)
    s = drop(t, i)
    m, q = pathidx(s, b)
    with np.load(pathw(t, b)) as f:
        E = f["e%d" % i]
        D = f["d%d" % i]
    assert E.shape[0] == m
    return q, m, E, D


@cache
def grow(s, t, n):
    r = []
    for u in combinations(range(len(t)), n):
        v = tuple((s[i] if i < len(s) else 0) + int(i in u) for i in range(len(t)))
        if any(i > j for i, j in zip(v, t)) or any(i < j for i, j in zip(v, v[1:])):
            continue
        r.append(tuple(i for i in v if i))
    return tuple(r)


@cache
def skew(s, t):
    # For one exterior group, Taylor path embedding in the dual seminormal representation.
    rows = [i for i, k in enumerate(t) if k > (s[i] if i < len(s) else 0)]
    assert len(rows) == sum(t) - sum(s)
    q = {tuple(rows): (1, 1)}
    todo = list(q)
    while todo:
        v = todo.pop()
        e, d = q[v]
        for i, (x, y) in enumerate(zip(v, v[1:])):
            if x >= y or t[x] == t[y]:
                continue
            f = v[:i] + (y, x) + v[i + 2 :]
            a = cont(t, y) - cont(t, x)
            r = (-e, -d * (a + 1) * inv(a - 1) % P)
            if f not in q:
                q[f] = r
                todo.append(f)
            else:
                assert q[f] == r
    z = inv(sum(e * d for e, d in q.values()))
    return {v: (e, d * z % P) for v, (e, d) in q.items()}


def lift(s, u, t):
    return {
        l + r: (e * g, d * f % P)
        for l, (e, d) in skew(s, u).items()
        for r, (g, f) in skew(u, t).items()
    }


def contentpath(s, t, v):
    b = list(s) + [0] * (len(t) - len(s))
    out = []
    for i in v:
        out.append(b[i] - i)
        b[i] += 1
    assert tuple(b) == t
    return tuple(out)


@cache
def swap(s, t, i, j):
    inp = tuple(v for v in grow(s, t, i) if t in grow(v, t, j))
    out = tuple(v for v in grow(s, t, j) if t in grow(v, t, i))
    q = z(len(out), len(inp))
    con = {}
    for k, v in enumerate(out):
        for e, (x, y) in lift(s, v, t).items():
            con[e] = k, y
    for l, u in enumerate(inp):
        state = {e: x for e, (x, y) in lift(s, u, t).items()}
        for r in range(j):
            for b in reversed(range(r, i + r)):
                c = Counter()
                for e, x in state.items():
                    y = contentpath(s, t, e)
                    d = y[b + 1] - y[b]
                    a = inv(d)
                    c[e] = (c[e] + a * x) % P
                    if abs(d) > 1:
                        e2 = e[:b] + (e[b + 1], e[b]) + e[b + 2 :]
                        c[e2] = (c[e2] + (1 - a) * x) % P
                state = {k: m for k, m in c.items() if m}
        for e, x in state.items():
            k, y = con[e]
            q[k, l] += x * y
        for e, (k, y) in con.items():
            assert (state.get(e, 0) - q[k, l] * lift(s, out[k], t)[e][0]) % P == 0
    return inp, out, q % P


@cache
def split(s, t, i, j):
    # Raw inclusion of a (i+j)-letter alternating submodule into the i,j-letter product
    if t not in grow(s, t, i + j):
        return {}
    q = skew(s, t)
    ans = {}
    for u in grow(s, t, i):
        if t not in grow(u, t, j):
            continue
        v = lift(s, u, t)
        E = sum(q[k][0] * y for k, (x, y) in v.items()) % P
        D = sum(q[k][1] * x for k, (x, y) in v.items()) % P
        assert all((q[k][0] - E * x) % P == 0 for k, (x, y) in v.items())
        ans[u] = E, D
    assert sum(x * y for x, y in ans.values()) % P == 1
    return ans


@cache
def colorok(a, n):
    return a in edges(n)


@cache
def shapeok(s, t, w):
    return s in paths(t, w)


def nextK(t, s, a, w):
    if not w:
        return
    for u in grow(s, t, w[0]):
        if not shapeok(u, t, w[1:]):
            continue
        for b, h in step(a):
            if colorok(b, len(w) - 1):
                yield u, b, h


def project(Q):
    n = len(Q)
    if n == 0:
        return 0, None, None
    if not Q.any():
        return 0, None, None
    if n <= 96 or os.getenv("CHECK"):
        assert np.array_equal(mm(Q, Q), Q)
    _, q, r = rr(Q, all=False)
    m = len(r)
    if m == n:
        return m, eye(n), eye(n)
    assert (int(Q.trace()) - m) % P == 0
    E = Q[:, r].copy(order="C")
    D = mm(invf(E[q]), Q[q])
    return m, E, D


def smat(s, a, v, c, i, j, head, head2):
    r, w, Y = swap(s, v, i, j)
    l, C, _ = local(a, c)
    x, b, h = head
    u, d, k = head2
    return (
        int(Y[w.index(u), r.index(x)])
        * int(C[l.index((d, k[0], k[1])), l.index((b, h[0], h[1]))])
        % P
    )


@cache
def rest(t, s, a, w):
    if not w:
        return (int(s == t and a == I), {}, None, None)
    if not colorok(a, len(w)) or not shapeok(s, t, w):
        return 0, {}, None, None
    off = 0
    ind = {}
    mult = w.count(w[0])
    for h in nextK(t, s, a, w):
        u, b, i = h
        p = rest(t, u, b, w[1:])[0]
        if not p:
            continue
        ind[h] = slice(off, off + p)
        off += p
    if not off:
        return 0, {}, None, None
    if mult == 1:
        return off, ind, None, None
    # Symmetric or exterior projector acting in already reduced tail
    M = eye(off)
    parts = defaultdict(list)
    for (u, b, j), k in ind.items():
        f, J, E, D = rest(t, u, b, w[1:])
        for (v, c, i), l in J.items():
            parts[v, c].append(((u, b, (j, i)), k, l, E, D))
    sign = (-1) ** (w[0] + 1) * (mult - 1)
    for (v, c), rows in parts.items():
        for x, k, l, E, _ in rows:
            for y, r, o, _, D in rows:
                m = smat(s, a, v, c, w[0], w[0], x, y)
                if not m:
                    continue
                if E is None and D is None:
                    i0, j0 = r.start + o.start, k.start + l.start
                    z1 = np.arange(o.stop - o.start)
                    M[i0 + z1, j0 + z1] = centre(M[i0 + z1, j0 + z1] + m * sign)
                elif E is None:
                    M[r, k.start + l.start : k.start + l.stop] = centre(
                        M[r, k.start + l.start : k.start + l.stop] + m * sign * D[:, o]
                    )
                elif D is None:
                    M[r.start + o.start : r.start + o.stop, k] = centre(
                        M[r.start + o.start : r.start + o.stop, k] + m * sign * E[l, :]
                    )
                else:
                    M[r, k] = centre(M[r, k] + m * sign * mm(D[:, o], E[l, :]))
    M = scale(centre(M), inv(mult))
    n, E, D = project(M)
    if len(M) > 1000 and os.getenv("VERBOSE"):
        print("R", s, a, w, off, n, flush=True)
    return n, ind, E, D


@cache
def layout(t, w):
    # w contains only nonsingle letters; prefix dimension sum(t)-sum(w)
    ind = {}
    k = 0
    for s in paths(t, w):
        for a in edges(len(w)):
            n = dim(s, a)
            if not n:
                continue
            h = rest(t, s, a, w)[0]
            if not h:
                continue
            ind[s, a] = slice(k, k + n * h), n, h
            k += n * h
    return k, ind


def whole(t, y):
    n = {}
    m = 0
    for w in configs(t, y):
        k, j = layout(t, w)
        if k:
            n[w] = slice(m, m + k)
            m += k
    return m, n


def dropw(w, x):
    l = list(w)
    l.remove(x)
    return tuple(l)


def sign(q):
    return -1 if q % 2 else 1


def put(d, key, v):
    if key in d:
        d[key] = centre(d[key] + v)
    else:
        d[key] = v


@cache
def pull(t, s, a, w, j):
    # Choose a letter j from the reduced tail. Coordinates in the reduced rest.
    n, R, E, D = rest(t, s, a, w)
    if not n:
        return {}
    if w[0] == j:
        if E is None:
            return {h: (eye(n)[l], eye(n)[:, l]) for h, l in R.items()}
        return {h: (E[l], D[:, l]) for h, l in R.items()}
    # first strip w0, strip j from rest, swap, restore w0 into rest
    r = dropw(w, j)
    idx = defaultdict(list)
    for (u, b, i), (e, d) in pull(t, s, a, w, w[0]).items():
        for (v, c, l), (f, g) in pull(t, u, b, w[1:], j).items():
            idx[v, c].append(((u, b, (i, l)), mm(f, e), mm(d, g)))
    q = {}
    for y, h, k in nextK(t, s, a, (j,) + r):
        m = rest(t, y, h, r)[0]
        if not m:
            continue
        X = zeros(m, n)
        Z = zeros(n, m)
        for (v, c, l), (f, g) in pull(t, y, h, r, w[0]).items():
            if (v, c) not in idx:
                continue
            lab = y, h, (k, l)
            for x, U, V in idx[v, c]:
                b = smat(s, a, v, c, w[0], j, x, lab)
                d = smat(s, a, v, c, j, w[0], lab, x)
                if b:
                    X = centre(X + b * mm(g, U))
                if d:
                    Z = centre(Z + d * mm(V, f))
        q[y, h, k] = centre(X), centre(Z)
    if os.getenv("CHECK"):
        assert not centre(sum(mm(g, f) for f, g in q.values()) - eye(n)).any()
    return q


def single(s, a, u, b, h):
    i = next(j for j in corners(u) if drop(u, j) == s)
    J, _, _, D = one(u, b, i)
    return D[:, J[a, h]]


@lru_cache(maxsize=40)
def single2(s, a, v, c, k):
    # Combine two newly split firsts with the prefix
    lab, T, B = local(a, c)
    out = zeros(dim(v, c), dim(s, a))
    for u, (x, _) in split(s, v, 1, 1).items():
        for (b, i, j), d in zip(lab, B[:, k]):
            y = int(d) * x % P
            if not y or not dim(u, b):
                continue
            out = centre(out + y * mm(single(u, b, v, c, j), single(s, a, u, b, i)))
    return centre(out)


def blocks(t, w, l, lo, hi):
    # Generate Kronecker pieces of the exact boundary from one input to one output signature.
    b = next(i for i in sorted(set(w)) if w.count(i) > l.count(i))
    r = dropw(w, b)
    p = tuple((Counter(l) - Counter(r)).elements())
    i, j = (1,) * (2 - len(p)) + p
    assert b == i + j
    q = sum(x + 1 for x in w[: w.index(b)])
    # move b to front, then act
    q2 = 1
    rr = l
    for a0 in p:
        q0 = sum(x + 1 for x in rr[: rr.index(a0)])
        rr = dropw(rr, a0)
        if q0 * (a0 - 1) % 2:
            q2 = -q2
    factor = (
        q2
        * w.count(b)
        * sign(q * (b - 1) + i * (1 + j))
        * comb(b, i)
        // (2 if i == j else 1)
    )
    for (s, a), (k, n, m) in lo.items():
        # pull input head out
        if i > 1 and (s, a) not in hi:
            continue
        for (v, c, o), (E, _) in pull(t, s, a, w, b).items():
            if b == 2:
                if (v, c) not in hi:
                    continue
                H = single2(s, a, v, c, o)
                if H.any():
                    yield hi[v, c][0], k, factor % P, H, E
                continue
            lab, _, B = local(a, c)
            for u, (x, _) in split(s, v, i, j).items():
                for (d, h, g), z1 in zip(lab, B[:, o]):
                    y = int(z1) * x * factor % P
                    if not y:
                        continue
                    if i == 1:
                        if (u, d) not in hi:
                            continue
                        pl = pull(t, u, d, l, j).get((v, c, g))
                        if pl is None:
                            continue
                        K = single(s, a, u, d, h)
                        C = mm(pl[1], E)
                        if K.any() and C.any():
                            yield hi[u, d][0], k, y, K, C
                    else:
                        pl = pull(t, s, a, l, i).get((u, d, h))
                        if pl is None:
                            continue
                        pl2 = pull(t, u, d, dropw(l, i), j).get((v, c, g))
                        if pl2 is None:
                            continue
                        C = mm(pl[1], mm(pl2[1], E))
                        if C.any():
                            yield hi[s, a][0], k, y, eye(n), C


def qlinks(w):
    for b in set(w):
        r = dropw(w, b)
        for i in range(1, b // 2 + 1):
            yield tuple(sorted(r + tuple(j for j in [i, b - i] if j > 1)))


def packet(t, w, l):
    return blocks(t, w, l, layout(t, w)[1], layout(t, l)[1])


def wr(t):
    return "".join(map(str, t)) or "_"
