"""Multiplication, odd Taylor translations, contractions and their composites."""

import gc
import resource
from functools import cache

import numpy as np

from characters import shapes
from colour import I, P
from field import centre, con, dir1, eye, mm, rr, zeros
from first_order import horiz, tr1, undo, vert
from young import (
    corners,
    dim,
    drop,
    dropw,
    layout,
    one,
    pull,
    rest,
    scale,
    sign,
    single,
    single2,
    split,
    whole,
)


def maplayout(t, y):
    return {k: s.stop - s.start for k, s in whole(t, y)[1].items()}


def flushC():
    for f in (rest, pull, single2, layout):
        f.cache_clear()


@cache
def send(t, v, s, r, a, w):
    # t to v horizontal insertion (total r-length strip passes from the end through all spectator letters back to the prefix s)
    m = rest(v, r, a, w)[0]
    n = rest(t, s, a, w)[0]
    if not m * n:
        return zeros(m, n)
    if not w:
        return eye(1)
    W = zeros(m, n)
    d = sum(s) - sum(r)
    for (u, b, k), (E, _) in pull(t, s, a, w, w[0]).items():
        for (h, c, l), (_, D) in pull(v, r, a, w, w[0]).items():
            if b != c or k != l or not horiz(u, h):
                continue
            f = tr1(s, r, h, u, d, w[0])[1]
            if f:
                W = centre(W + f * mm(mm(D, send(t, v, u, h, b, w[1:])), E))
    return centre(W)


@cache
def pure(s, v, a, k):
    # Tensor the invariant in Sym^d(g) on the left, reproject to v
    if not s:
        assert a == I and len(v) == 1
        return eye(dim(v, I))[:, k : k + 1]
    W = zeros(dim(v, a), dim(s, a))
    d = sum(v) - sum(s)
    i = corners(s)[0]
    l = drop(s, i)
    idx, _, E, _ = one(s, a, i)
    for j in corners(v):
        r = drop(v, j)
        if not horiz(l, r):
            continue
        h = tr1(l, r, v, s, -d, 1)[1]
        if not h:
            continue
        for (b, u), sel in idx.items():
            if not dim(r, b):
                continue
            W = centre(W + h * mm(mm(single(r, b, v, a, u), pure(l, r, b, k)), E[sel]))
    return centre(W)


def terms(t, v, y, op, k):
    d = sum(v) - sum(t)
    Y = y + d if op == "M" else y
    L = maplayout(t, y)
    D = maplayout(v, Y)
    for w in L:
        for (s, a), (old, n, h) in layout(t, w)[1].items():
            if op == "M":
                if w not in D:
                    continue
                for (q, b), (new, o, i) in layout(v, w)[1].items():
                    if b != a or not horiz(s, q):
                        continue
                    F = send(t, v, s, q, a, w)
                    if F.any():
                        yield w, old, w, new, 1, pure(s, q, a, k), F
                continue
            # translate last prefix first
            l = (2,) + w
            if s and l in D:
                dst = layout(v, l)[1]
                for p, b, g, U in undo(s, a):
                    if (p, b) not in dst:
                        continue
                    for (q, c, z), (_, Z) in pull(v, p, b, l, 2).items():
                        if c != a or g != z or not vert(s, q):
                            continue
                        h = split(p, q, 1, 1)[s][1]
                        F = send(t, v, s, q, a, w)
                        if h and F.any():
                            yield w, old, l, dst[p, b][0], h * sum(s) % P, U, mm(Z, F)
            for i in sorted(set(w)):
                r = dropw(w, i)
                l = tuple(sorted(r + (i + 1,)))
                if l not in D or (s, a) not in layout(v, l)[1]:
                    continue
                j = (
                    sum(q - 1 for q in w[: w.index(i)]) * (i - 1)
                    + sum(q - 1 for q in l[: l.index(i + 1)]) * i
                )
                dst = layout(v, l)[1][s, a][0]
                F = zeros(
                    (dst.stop - dst.start) // n,
                    (old.stop - old.start) // n,
                )
                for (u, b, f), (E, _) in pull(t, s, a, w, i).items():
                    for (q, c, g), (_, Z) in pull(v, s, a, l, i + 1).items():
                        if b != c or f != g or not vert(u, q):
                            continue
                        h = split(s, q, i, 1)[u][1]
                        H = send(t, v, u, q, b, r)
                        if h and H.any():
                            F = centre(F + h * mm(mm(Z, H), E))
                if F.any():
                    yield w, old, l, dst, sign(j) * w.count(i), None, centre(F)


def applyH(t, v, y, r, op, k=0):
    l = maplayout(v, y + sum(v) - sum(t) if op == "M" else y)
    h = next(iter(r.values())).shape[1]
    R = {a: zeros(n, h) for a, n in l.items()}
    for w, x, q, z, c, U, V in terms(t, v, y, op, k):
        if w not in r:
            continue
        B = r[w][x]
        if not B.any():
            continue
        if U is None:
            a = con(B).reshape(-1, h * V.shape[1])
        else:
            a = mm(U, con(B).reshape(U.shape[1], -1))
        B = a.reshape(len(a), V.shape[1], h).transpose(1, 0, 2)
        G = (
            mm(V, B.reshape(V.shape[1], -1))
            .reshape(len(V), len(a), h)
            .transpose(1, 0, 2)
        )
        R[q][z] = centre(R[q][z] + scale(G.reshape(-1, h), c))
    return {x: centre(a).astype("b") for x, a in R.items()}


def needs(t, h):
    for p in shapes(t):
        q = sum(t) - sum(p)
        if not p or q == 0 or q > h or not horiz(p, t):
            continue
        if q == 1:
            yield p, "T", 0
        else:
            for k in range(dim((q,), I)):
                yield p, "M", k


def clearcup():
    for f in [tr1, send, undo, pure]:
        f.cache_clear()
    flushC()


def nfile(t, y, last):
    return dir1 / ("prod" + "".join(map(str, t)) + "_" + str(y) + last + ".npz")


def mem():
    return resource.getrusage(0).ru_maxrss // 10**6


def joinp(rows):
    return np.vstack(list(rows.values()))


def loadprod(t, y, last=""):
    with np.load(nfile(t, y, last)) as f:
        return {tuple(map(int, k)) if k != "_" else (): f[k] for k in f.files}


def save(t, y, last, rows):
    np.savez(
        nfile(t, y, last), **{("".join(map(str, w)) or "_"): v for w, v in rows.items()}
    )


@cache
def check(t, y, last=""):
    if nfile(t, y, last).exists():
        return True
    if y < 2 or sum(t) < y or not t or t[0] < 2:
        return False
    if t == (2,) and y == 2:
        save(t, y, last, {(): np.ones((1, 1), "b")})
        return True
    work = []
    for p, u, k in needs(t, 2):
        if last and u not in last:
            continue
        n = y - 2 * (u == "M")
        if check(p, n):
            work.append((p, n, u, k))
    if not work:
        return False
    result = {}
    for p, n, u, k in work:
        old = loadprod(p, n)
        if not old:
            continue
        X = applyH(p, t, n, old, u, k)
        for w, v in X.items():
            result.setdefault(w, []).append(v)
    if not result:
        return False
    result = {w: np.hstack(l) for w, l in result.items()}
    K = joinp(result)
    rng = np.random.default_rng(781 + len(K))
    J = rr(
        con(
            K[rng.choice(len(K), min(len(K), max(240, 3 * K.shape[1])), replace=False)]
        ),
        all=False,
        free=True,
    )[2]
    if last:
        print("products", t, y, last, K.shape, len(J), flush=True)
    if len(K) > 12000:
        clearcup()
        gc.collect()
    if len(J):
        save(t, y, last, {w: x[:, J] for w, x in result.items()})
        return True
    return False


@cache
def back(t, v, s, r, a, w):
    n = rest(v, r, a, w)[0]
    m = rest(t, s, a, w)[0]
    if not m * n:
        return zeros(m, n)
    if not w:
        return eye(1)
    W = zeros(m, n)
    for (u, b, k), (_, D) in pull(t, s, a, w, w[0]).items():
        for (h, c, l), (E, _) in pull(v, r, a, w, w[0]).items():
            if b != c or k != l or not horiz(u, h):
                continue
            f = tr1(s, r, h, u, -1, w[0])[0]
            if f:
                W = centre(W + f * mm(mm(D, back(t, v, u, h, b, w[1:])), E))
    return centre(W)


def downward(v, t, y, B):
    L = maplayout(t, y)
    m = next(iter(B.values())).shape[1]
    G = {w: zeros(n, m) for w, n in L.items()}
    for w, A in B.items():
        if not A.any():
            continue
        for j in sorted(set(w)):
            l = dropw(w, j)
            u = tuple(sorted(l + (j - 1,))) if j > 2 else l
            if u not in G:
                continue
            sig = sign(sum(x - 1 for x in w[: w.index(j)]) * (j - 1))
            if j > 2:
                sig *= sign(sum(x - 1 for x in u[: u.index(j - 1)]) * (j - 2))
            coeff = sig * j * (j - 1) * w.count(j)
            idx = layout(t, u)[1]
            for (s, a), (sl, n, f) in layout(v, w)[1].items():
                if not A[sl].any():
                    continue
                for (r, c, o), (E, _) in pull(v, s, a, w, j).items():
                    for q, (e, _) in split(s, r, j - 1, 1).items():
                        if not e or not rest(t, q, c, l)[0]:
                            continue
                        R = mm(back(t, v, q, r, c, l), E)
                        if not R.any():
                            continue
                        if j == 2:
                            if (q, c) not in idx:
                                continue
                            sl2, h, z = idx[q, c]
                            X = mm(single(s, a, q, c, o), con(A[sl]).reshape(n, -1))
                        else:
                            if (s, a) not in idx:
                                continue
                            ent = pull(t, s, a, u, j - 1).get((q, c, o))
                            if ent is None:
                                continue
                            R = mm(ent[1], R)
                            sl2, h, z = idx[s, a]
                            X = con(A[sl]).reshape(n, -1)
                        F = mm(R, X.reshape(h, f, m).transpose(1, 0, 2).reshape(f, -1))
                        G[u][sl2] = centre(
                            G[u][sl2]
                            + scale(
                                F.reshape(z, h, m).transpose(1, 0, 2).reshape(-1, m),
                                coeff * int(e),
                            )
                        )
    return {w: centre(M).astype("b") for w, M in G.items()}


def F(target, y, X):
    ans = {}
    for i in corners(target):
        t = drop(target, i)
        v = applyH(t, target, y, downward(target, t, y, X), "T")
        for w, x in v.items():
            ans[w] = centre(con(ans[w]) + con(x)).astype("b") if w in ans else x
    return ans
