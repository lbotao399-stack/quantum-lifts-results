"""A jet signature lists the sizes of its nonsingle letters in increasing order."""

import gc

import numpy as np

from characters import configs, nc
from field import ROOT, centre, con, dir1, mul8
from linear import certify, indices
from young import layout, one, packet, pull, qlinks, rest, scale, single2, wr

S = (6, 6, 6)
V = (5, 5, 5, 2)
W = (4, 4, 4, 2, 2)
labels = dict(z="2222", u="223", a="24", b="33", p="5")


def parse(s):
    return tuple(map(int, s)) if s != "_" else ()


def witness():
    with np.load(ROOT / "witness.npz") as f:
        return {k: v for k, v in f.items()}


def zero(n, h):
    return np.zeros((n, h), dtype="b")


def combine(a, b):
    assert a.shape == b.shape
    z = np.empty(a.shape, "b")
    for i in range(0, len(a), 4096):
        sl = slice(i, i + 4096)
        z[sl] = centre(con(a[sl]) + con(b[sl]))
    return z


def total(t, y):
    return {wr(w): nc(t, w) for w in configs(t, y) if nc(t, w)}


def dimensions():
    for t, lower, upper in [(S, 12, 15), (V, 11, 14), (W, 10, 13)]:
        for y in range(lower, upper + 1):
            d = total(t, y)
            for w in configs(t, y):
                assert nc(t, w) == layout(t, w)[0], (t, w)
            print("dimensions", wr(t), y, sum(d.values()), d, flush=True)
            clear()


def clear():
    for f in (layout, single2, one, rest, pull):
        f.cache_clear()
    gc.collect()


def key(t, x, y):
    return wr(t) + "-" + x + "-" + y


def connects(x, y):
    return parse(y) in qlinks(parse(x))


def pack(t, x, y):
    return concatenate(key(t, x, y), t, [x], [y])


def concatenate(stem, t, xs, ys):
    """Sum of rectangular Kronecker blocks in cochain order."""
    fs = dir1 / (stem + ".bin")
    if fs.exists():
        return fs
    rows = [nc(t, parse(y)) for y in ys]
    cols = [nc(t, parse(x)) for x in xs]
    with fs.with_suffix(".part").open("wb") as f:
        np.array([sum(rows), sum(cols)], np.int32).tofile(f)
        for i, x in enumerate(xs):
            for j, y in enumerate(ys):
                if not connects(x, y):
                    continue
                assert layout(t, parse(x))[0] == cols[i]
                assert layout(t, parse(y))[0] == rows[j]
                for r, c, k, A, B in packet(t, parse(x), parse(y)):
                    Z = scale(A, k).astype("b")
                    if not Z.any() or not B.any():
                        continue
                    np.array(
                        [
                            r.start + sum(rows[:j]),
                            c.start + sum(cols[:i]),
                            *A.shape,
                            *B.shape,
                        ],
                        np.int32,
                    ).tofile(f)
                    Z.tofile(f)
                    B.astype("b").tofile(f)
    fs.with_suffix(".part").rename(fs)
    clear()
    return fs


def apply(path, v, transpose=False):
    """Apply the sparse factors, in either direction, without forming the matrix."""
    with open(path, "rb") as file:
        m, n = map(int, np.fromfile(file, "i", count=2))
        if transpose:
            m, n = n, m
        assert n == v.shape[0]
        g = zero(m, v.shape[1])
        while True:
            s = np.fromfile(file, "i", count=6)
            if not len(s):
                break
            k, j, a, b, c, d = map(int, s)
            A = np.fromfile(file, "b", count=a * b).reshape(a, b)
            B = np.fromfile(file, "b", count=c * d).reshape(c, d)
            if transpose:
                k, j, a, b, c, d = j, k, b, a, d, c
                A = A.T
                B = B.T
            X = v[j : j + b * d]
            h = X.shape[1]
            if not X.any():
                continue
            if a * d < b * c:
                H = mul8(A, X.reshape(b, -1)).reshape(a, d, h).transpose(1, 0, 2)
                F = mul8(B, H.reshape(d, -1)).reshape(c, a, h).transpose(1, 0, 2)
                g[k : k + a * c] = combine(g[k : k + a * c], F.reshape(-1, h))
            else:
                H = (
                    mul8(B, X.reshape(b, d, h).transpose(1, 0, 2).reshape(d, -1))
                    .reshape(c, b, h)
                    .transpose(1, 0, 2)
                )
                mul8(A, H.reshape(b, -1), g[k : k + a * c].reshape(a, -1))
    return g


def classical(t, y, columns, transpose=False):
    """Include every input and every reached output signature."""
    src, dst = total(t, y), total(t, y + 1)
    if transpose:
        src, dst = dst, src
    h = next(iter(columns.values())).shape[1]
    assert set(columns) <= set(src)
    output = {l: zero(n, h) for l, n in dst.items()}
    for w, M in columns.items():
        assert M.shape == (src[w], h)
        if not M.any():
            continue
        for l in dst:
            u, v = (l, w) if transpose else (w, l)
            if connects(u, v):
                output[l] = combine(output[l], apply(pack(t, u, v), M, transpose))
    return output


def closed(t, y, cols, transpose=False):
    error = classical(t, y, cols, transpose)
    assert not any(v.any() for v in error.values())
    print(
        "zero transpose" if transpose else "zero differential",
        wr(t),
        y,
        sum(len(v) for v in error.values()),
        next(iter(cols.values())).shape[1],
        flush=True,
    )


def rowcol(items):
    return [np.concatenate(q) for q in zip(*items)]


def verify_diagonal(t, x, y, values, rhs=None):
    path = pack(t, x, y)
    r = 0
    rem = rhs.copy() if rhs is not None else None
    sol = zero(nc(t, parse(x)), rhs.shape[1]) if rhs is not None else None
    for j, n in enumerate(values):
        stem = key(t, x, y) + ("+" + str(j) if len(values) > 1 else "")
        if rhs is not None:
            p, X = certify(stem, path, -rem)
            sol = combine(sol, X)
            rem = combine(rem, apply(path, X))
            assert not rem[rowcol(indices(stem))[0]].any()
        else:
            p = certify(stem, path)
        assert p == n
        r += p
    if rhs is not None:
        return r, sol, rem
    return r
