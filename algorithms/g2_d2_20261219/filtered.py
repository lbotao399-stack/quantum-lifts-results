"""Boundary rank improvements across three layers of the jet filtration."""

import numpy as np

from blocks import (
    V,
    W,
    apply,
    clear,
    closed,
    combine,
    concatenate,
    connects,
    pack,
    parse,
    rowcol,
    total,
    verify_diagonal,
    zero,
)
from characters import nc
from colour import fm
from field import con, dir1, invf, kernel, mul8, rr
from linear import certify, indices
from products import check, clearcup, loadprod
from ranks import random_columns, triple
from young import wr


def size(t, s):
    return nc(t, parse(s))


def thin(z):
    i, j = rr(con(z), all=False, free=True)[1:]
    return i, j, invf(con(z[np.ix_(i, j)])).astype("b")


def rank8(z):
    return len(rr(con(z), all=False, free=True)[1])


def augmented(t):
    if t == W:
        with np.load(dir1 / "columns.npz") as f:
            return dict(f.items())
    assert check(V, 12, "M")
    a = {wr(w): v for w, v in loadprod(V, 12, "M").items()}
    assert all(v.shape[1] == 56 for v in a.values())
    clearcup()
    clear()
    closed(V, 12, a)
    return a


def reduce_high(t, xs, ys, C):
    name, h, s, r, delta = (
        ("hi11", 301, 716, 30771, 0) if t == V else ("wh10", 1110, 314, 58585, 34)
    )
    A = concatenate(name, t, xs, ys)
    G = random_columns(sum(size(t, k) for k in xs), h, s)
    Y = np.hstack([apply(A, G), np.vstack([C[y] for y in ys])])
    n, D = certify(name, A, -Y)
    assert n == r
    E = combine(Y, apply(A, D))
    assert not E[rowcol(indices(name))[0]].any()
    D[:, :h] = combine(D[:, :h], G)
    i, j, B = thin(E[:, :h])
    assert len(i) == delta
    rem = E[:, h:]
    H = D[:, h:]
    if len(j):
        coeff = mul8(B, rem[i])
        rem = combine(rem, -mul8(E[:, j], coeff))
        H = combine(H, -mul8(D[:, j], coeff))
    assert not rem.any()
    K = kernel(con(E[:, :h]), free=True).astype("b")
    assert not mul8(E[:, :h], K).any()
    print("high rank", n, "transferred", len(i), flush=True)
    return n + delta, np.hstack([mul8(D[:, :h], K), H]), h - delta


def cross(t, xs, G, y):
    out = zero(size(t, y), G.shape[1])
    o = 0
    for x in xs:
        h = size(t, x)
        if connects(x, y):
            print("cross", x, y, flush=True)
            out = combine(out, apply(pack(t, x, y), G[o : o + h]))
        o += h
    assert o == len(G)
    return out


def reduction(t, xs, G, h, C):
    y = "2223"
    x = "22223"
    E = cross(t, xs, G, y)
    E[:, h:] = combine(E[:, h:], C[y])
    g = random_columns(size(t, x), h, 718 if t == V else 331)
    E[:, :h] = combine(E[:, :h], apply(pack(t, x, y), g))
    values = [34266, 47084] if t == V else [14179, 47737, 30870]
    r, X, R = triple(t, x, values, E)
    X[:, :h] = combine(X[:, :h], g)
    i, j, B = thin(R[:, :h])
    assert len(j) == (10 if t == V else 445)
    print("middle rank", r, "transferred", len(i), flush=True)
    extra = combine(R[:, h:], -mul8(R[:, j], mul8(B, R[i, h:])))
    if t == W:
        A, Y = np.hsplit(extra, 2)
        i0, j0, D = thin(A)
        assert list(j0) == list(range(6))
        M = mul8(D, Y[i0])
        assert np.array_equal(mul8(A, M), Y)
        p = list(map(int, fm(M).charpoly()))
        assert p == [53, 65, 46, 59, 209, 130, 1]
        print("action", M.tolist(), "characteristic (constant first)", p, flush=True)
        R = R[:, :h]
        G = G[:, :h]
        X = X[:, :h]
    else:
        assert rank8(extra) == 7
    K = kernel(con(R), free=True).astype("b")
    assert not mul8(R, K).any()
    base = h - len(j)
    if t == V:
        assert not K[h:, :base].any() and K.shape[1] == base + 49
        P = mul8(C["22222"], K[h:])
    else:
        assert K.shape[1] == base
        P = zero(size(t, "22222"), base)
    return r + len(j), mul8(G, K), mul8(X, K), P, base


def filtered(t):
    if t == V:
        xs = "44 234 2224 333 2233".split()
        ys = "34 224 233".split()
    else:
        assert t == W
        xs = "35 225 44 234 2224 333 2233".split()
        ys = "25 34 224 233".split()
    n = 11 if t == V else 10
    assert set(xs + ["22223", "222222"]) == set(total(t, n))
    assert set(ys + ["2223", "22222"]) == set(total(t, n + 1))
    C = augmented(t)
    a, G, h = reduce_high(t, xs, ys, C)
    b, H, X, P, base = reduction(t, xs, G, h, C)
    del G
    E = combine(P, cross(t, xs, H, "22222"))
    E = combine(E, apply(pack(t, "22223", "22222"), X))
    del H, X, P
    c, _, R = verify_diagonal(t, "222222", "22222", [36694 if t == V else 28453], E)
    w = rank8(R[:, :base])
    assert w == (235 if t == V else 416)
    q = a + b + c + w
    print("pure rank", c, "transferred", w, "total", q, flush=True)
    if t == V:
        assert rank8(R) == w + 12 and q == 149060
        assert q + 7 + 12 + 147710 == sum(total(V, 12).values())
        print("boundary plus products", q + 7 + 12, flush=True)
    else:
        assert q == 180719 and q + 6 + 167213 == sum(total(W, 11).values())
        print("boundary plus cycles", q + 6, flush=True)
