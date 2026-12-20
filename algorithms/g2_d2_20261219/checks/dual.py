"""Rebuild the complete target transpose from local tensor substitutions.

No call to the primary split, compressed active-letter maps, or packed matrix reader.
Run through checks/run.py for a fresh private cache.
"""

from functools import cache
from itertools import permutations, product
from math import comb

import numpy as np

import review_colour as colours
import review_slots as slots
from colour import I
from field import ROOT, mul8
from review import head, index
from review_slots import reduce
from young import dim, layout, rest

T = (4, 4, 4, 2, 2)


@cache
def alternating(s, t, k):
    if k <= 3:
        return slots.projector(s, t, k)
    # The signed projector applied to the first increasing word, then
    # its transpose functional found by an independent full signed average.
    labels = slots.tableaux(s, t)
    j = slots.indices(s, t)[tuple(sorted(labels[0]))]
    m = len(labels)
    allrows = np.eye(m, dtype="b")
    M = np.zeros((m, m), np.int32)
    for p in permutations(range(k)):
        eps = (-1) ** sum(x > y for a, x in enumerate(p) for y in p[a + 1 :])
        M += eps * slots.permute(s, t, allrows, p).astype("i")
    M %= 251
    v = M[:, j] * pow(int(M[j, j]), -1, 251) % 251
    d = M[j] * pow(int(M[j] @ v), -1, 251) % 251
    assert d @ v % 251 == 1
    return tuple((u, int(x), int(y)) for u, x, y in zip(labels, v, d))


@cache
def frame(s, w):
    p = slots.paths(s, T, w)
    ids = slots.indices(s, T)
    X = np.zeros((len(ids), len(p)), "b")
    D = np.zeros((len(p), len(ids)), "b")
    for j, ps in enumerate(p):
        for factors in product(
            *(alternating(b, c, k) for b, c, k in zip((s,) + ps, ps, w))
        ):
            i = ids[sum((h[0] for h in factors), ())]
            x = d = 1
            for _, u, v in factors:
                x = x * u % 251
                d = d * v % 251
            X[i, j] = (x + 125) % 251 - 125
            D[j, i] = (d + 125) % 251 - 125
    assert np.array_equal(mul8(D, X), np.eye(len(p), dtype="b"))
    return X, D


@cache
def unfold(s, a, w):
    if not w:
        assert s == T and a == I
        return (np.ones((1, 1, 1), "b"),) * 2
    u = slots.paths(s, T, w)
    v = colours.paths(a, I, len(w))
    k, boxes, e, d = rest(T, s, a, w)
    X = np.zeros((len(u), len(v), k), "b")
    Y = np.zeros_like(X)
    for (q, c, j), b in boxes.items():
        iu = head(u, 1)[(q,)]
        iv = head(v, 1)[((c, j),)]
        G, H = unfold(q, c, w[1:])
        if e is not None:
            G = mul8(G.reshape(-1, G.shape[2]), e[b]).reshape(len(iu), len(iv), k)
            H = mul8(H.reshape(-1, H.shape[2]), d[:, b].T).reshape(len(iu), len(iv), k)
            b = slice(None)
        X[np.ix_(iu, iv) + (b,)] = G
        Y[np.ix_(iu, iv) + (b,)] = H
    if k:
        assert np.array_equal(
            mul8(Y.reshape(-1, k).T, X.reshape(-1, k)), np.eye(k, dtype="b")
        )
    return X, Y


@cache
def exchange(a, c):
    V = np.hstack([colours.tree(a, p, I) for p in colours.paths(a, c, 2)])
    R = V.reshape(14, 14, -1).transpose(1, 0, 2).reshape(196, -1)
    i, U = colours.solve_columns(V)
    M = U @ R[i] % 251
    assert not ((V @ M - R) % 251).any()
    return reduce(M)


@cache
def local_move(a, n, k, split):
    # Work in the order in which the input was written. Split in place and
    # only then sort the result by block length.
    P = colours.paths(a, I, n)
    Q = colours.paths(a, I, n + int(split))
    ids = {v: i for i, v in enumerate(Q)}
    M = np.zeros((len(Q), len(P)), "b")
    l = k + 2 - int(split)
    for i, p in enumerate(P):
        b = p[k - 1][0] if k else a
        c = p[l - 1][0]
        S = colours.reduced(b, c, "Q0") if split else exchange(b, c)
        r = colours.paths(b, c, l - k).index(p[k:l])
        for z, part in enumerate(colours.paths(b, c, 2)):
            M[ids[p[:k] + part + p[l:]], i] = S[z, r]
    return M


@cache
def colour_map(a, n, k, order):
    v = list(range(n + 1))
    M = local_move(a, n, k, True)
    for i, u in enumerate(order):
        j = v.index(u)
        for h in reversed(range(i, j)):
            v[h], v[h + 1] = v[h + 1], v[h]
            M = mul8(local_move(a, n + 1, h, False), M)
    return M


@cache
def angle(s, w, z, perm):
    P = frame(s, w)[0]
    R = frame(s, z)[1]
    M = slots.permute(s, T, P, perm)
    return mul8(R, M)


def expand_dual(s, a, z, H):
    d = z.count(1)
    w = z[d:]
    t = slots.paths(s, T, z)
    c = colours.paths(a, I, len(z))
    out = layout(T, w)[1]
    A = np.zeros((dim(s, a) * 4, len(t), len(c)), dtype="b")
    for u, i in head(t, d).items():
        for v, k in head(c, d).items():
            p, b = (u[-1], v[-1][0]) if d else (s, a)
            if (p, b) not in out:
                continue
            sl, m, h = out[p, b]
            M = H[w][sl]
            if not M.any():
                continue
            M = M.reshape(m, h * 4)
            pieces = list(zip((s,) + u, u, (a,) + tuple(x for x, j in v), v))
            for pre, cur, x, (y, r) in reversed(pieces):
                if not dim(pre, x):
                    break
                M = mul8(index(pre, cur, x, y, r)[1].T, M)
            else:
                M = M.reshape(-1, h, 4).transpose(0, 2, 1).reshape(-1, h)
                Y = unfold(p, b, w)[1]
                B = mul8(M, Y.reshape(-1, h).T)
                A[np.ix_(np.arange(len(A)), i, k)] = B.reshape(len(A), len(i), len(k))
    return A


def splits(w):
    for k, n in enumerate(w):
        # The five indistinguishable pairs have identical contributions.
        if w == (2,) * 5 and k:
            continue
        for i in range(1, n // 2 + 1):
            j = n - i
            raw = w[:k] + (i, j) + w[k + 1 :]
            order = tuple(sorted(range(len(raw)), key=raw.__getitem__))
            z = tuple(raw[h] for h in order)
            e = sum(q - 1 for q in w[:k]) + i * (j + 1)
            e += sum(
                (raw[x] - 1) * (raw[y] - 1)
                for h, x in enumerate(order)
                for y in order[h + 1 :]
                if x > y
            )
            coeff = (
                (-1) ** e * (comb(n, i) // (1 + (i == j))) * (5 if w == (2,) * 5 else 1)
            )
            r = np.cumsum([0] + list(raw))
            perm = tuple(x for h in order for x in range(r[h], r[h + 1]))
            yield z, k, perm, order, coeff


def test(w, H):
    n, blocks = layout(T, w)
    old = None
    for (s, a), (_, f, m) in sorted(blocks.items()):
        if s != old:
            old = s
            slots.reset()
            frame.cache_clear()
            angle.cache_clear()
        X = unfold(s, a, w)[0]
        R = np.zeros((4 * f, m), "i")
        for z, k, perm, order, coeff in splits(w):
            M = angle(s, w, z, perm)
            if not M.any():
                continue
            C = colour_map(a, len(w), k, order)
            if not C.any():
                continue
            U = expand_dual(s, a, z, H)
            if not U.any():
                continue
            r, h, l = U.shape
            Y = (
                mul8(M.T, U.transpose(1, 0, 2).reshape(h, -1))
                .reshape(-1, r, l)
                .transpose(1, 0, 2)
            )
            V = mul8(Y.reshape(-1, l), C).reshape(r, -1)
            R += coeff * mul8(V, X.reshape(-1, m)).astype("i")
        assert not (R % 251).any(), (s, a, w)
    unfold.cache_clear()
    colour_map.cache_clear()
    local_move.cache_clear()
    print("independent transpose", w, n, "x 4 passed", flush=True)
    return n


def main():
    with np.load(ROOT / "witness.npz") as D:
        H = {
            s: D["dual_" + k]
            for s, k in [
                ((2,) * 4, "z"),
                ((2, 2, 3), "u"),
                ((2, 4), "a"),
                ((3, 3), "b"),
                ((5,), "p"),
            ]
        }
    assert (
        sum(
            test(w, H)
            for w in [(2, 5), (3, 4), (2, 2, 4), (2, 3, 3), (2, 2, 2, 3), (2,) * 5]
        )
        == 347938
    )


if __name__ == "__main__":
    main()
