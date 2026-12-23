"""Byte storage and verified pivot updates for last-operation relations at 251."""

import ctypes as ct
from collections import defaultdict
from functools import cache
from itertools import product
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

from cubic import present, shape
from verify import CXX, LIB, build, run
from primaries.verify import code
import relproject

if not __debug__:
    raise RuntimeError("enable assertions")
r = present.r
P = 251


@cache
def library():
    with TemporaryDirectory() as tmp:
        d = Path(tmp).resolve()
        build(d, ())
        flags = ["-dynamiclib"] if sys.platform == "darwin" else ["-fPIC", "-shared"]
        run(
            d,
            [
                CXX,
                "-O3",
                "-std=c++20",
                "-ffp-contract=off",
                *flags,
                "compressed.cpp",
                *LIB,
                "-o",
                "compressed.so",
            ],
        )
        backend = ct.CDLL(str(d / "compressed.so"))
    b = np.ctypeslib.ndpointer(np.uint8, ndim=2, flags=("C_CONTIGUOUS", "ALIGNED"))
    i = np.ctypeslib.ndpointer(np.int32, ndim=1, flags=("C_CONTIGUOUS", "ALIGNED"))
    backend.rank8.argtypes = [ct.c_int, ct.c_int, b]
    backend.step8.argtypes = [ct.c_int, ct.c_int, ct.c_int, b, b, b, i]
    backend.mm8.argtypes = [ct.c_int, ct.c_int, ct.c_int, b, b, b]
    backend.mm8.restype = None
    return backend


def u8(x):
    if x.size:
        assert x.dtype.kind in "iu" and x.min() >= 0 and x.max() < 251
    return np.ascontiguousarray(x, np.uint8)


def rank(x):
    return library().rank8(*x.shape, u8(x)) if x.size else 0


def step(T, A):
    n, w = A.shape
    assert T.shape[0] == n
    B = np.empty((n, w), np.uint8)
    free = np.empty(n, np.int32)
    r = library().step8(T.shape[1], n, w, u8(T.T), u8(A), B, free)
    if not r:
        return A, list(range(n))
    return B[: n - r], free[: n - r].tolist()


def mm(A, B):
    assert A.ndim == B.ndim == 2 and A.shape[1] == B.shape[0]
    m, n = A.shape
    k = B.shape[1]
    if not m * n * k:
        return np.zeros((m, k), np.int64)
    if m * n * k < 8000:
        return A.astype(np.int64, copy=False) @ B.astype(np.int64, copy=False) % 251
    C = np.empty((m, k), np.uint8)
    library().mm8(m, n, k, u8(A), u8(B), C)
    return C.astype(np.int64)


def audit():
    from flint import nmod_mat

    def flint(A):
        return nmod_mat(A.shape[0], A.shape[1], A.ravel().tolist(), 251)

    rng = np.random.default_rng(77)
    for m, n, k, w in [
        (13, 25, 9, 32),
        (4, 35, 4, 19),
        (12, 14, 0, 7),
        (150, 144, 116, 212),
        (256, 355, 158, 137),
        (9, 75, 63, 200),
        (550, 390, 234, 642),
        (333, 1389, 294, 153),
    ]:
        a, b, c = [
            rng.integers(251, size=sz, dtype=np.int64)
            for sz in [(m, k), (k, n), (m, w)]
        ]
        T = mm(a, b)
        assert np.array_equal(T, a @ b % 251)
        Z = rank(T)
        S, free = step(T, u8(c))
        F, r = flint(T.T).rref()
        assert r == Z
        if r:
            G = np.array(F.tolist(), np.int64)[:r]
            v = np.argmax(G != 0, axis=1)
            assert free == [i for i in range(m) if i not in v]
            E = -G[:, free].T % 251
            V = (c[free] + E @ c[v]) % 251
        else:
            V = c
        assert np.array_equal(V, S)
        print("FLINT control", m, n, k, w, r)


def reduce(b, parents, size, Z, stable, degrees, commutators, probe, control):
    r.end = b
    r.paths.cache_clear()
    full = np.eye(size, dtype=np.uint8)
    labels = list(range(size))
    rng = np.random.default_rng(19)
    expect = max(stable, Z.shape[0])
    words = [(1, 1)]
    for j in degrees:
        words.extend((i, j) for i in (1, *degrees) if i <= j)
    words += [
        (1,) * k + (i, j)
        for k in range(1, commutators + 1)
        for i, j in product(degrees, repeat=2)
    ]

    # The parent maps are views into the same accumulated projection.
    def install():
        for a, sl in parents.items():
            r.A[a, b] = full[:, sl]

    install()
    for key in words:
        if len(labels) == expect:
            break
        u = sum(key)
        y = b[1] - sum(i for i in key if i != 1)
        for src in r.H:
            if len(labels) == expect:
                break
            s, v = src
            if (
                v != y
                or sum(s) + u != sum(b[0])
                or len(s) > len(b[0])
                or any(i > j for i, j in zip(s, b[0]))
            ):
                continue
            h = len(r.tabs(s, b[0]))
            if not h:
                continue
            r.offset = len(labels)
            W = (
                np.eye(h, dtype=np.int64)
                if h <= probe
                else rng.integers(P, size=(probe, h))
            )
            # Contract tableaux before forming the dense columns.
            M = relproject.sample(src, key, W)
            if control and h <= 65 and h * r.offset * r.H[src] <= 50000:
                r.paths.cache_clear()
                X = r.generators(src, key)
                assert np.array_equal(M, mm(W, X.reshape(h, -1)).reshape(M.shape)), (
                    b,
                    src,
                    key,
                )
                r.paths.cache_clear()
            A = M.transpose(1, 0, 2).reshape(len(labels), -1)
            A = A[:, np.any(A, axis=0)]
            if not A.size:
                continue
            assert not mm(Z[:, labels], A).any(), (b, src, key)
            B, free = step(A, full)
            if len(free) == len(labels):
                continue
            labels = [labels[j] for j in free]
            assert len(labels) >= expect
            full = B
            install()
    assert np.array_equal(full[:, labels], np.eye(len(labels), dtype=np.uint8))
    assert np.array_equal(mm(Z[:, labels], full), Z)
    return full, labels, size - len(labels)


def reduce_all(
    z, prior, todo, cart, control, *, degrees=(2, 3), commutators=3, probe=14
):
    assert degrees in ((2, 3), (2, 3, 4))
    with patch.object(relproject, "mm", mm):
        return _present(z, prior, todo, cart, control, degrees, commutators, probe)


def _present(z, prior, todo, cart, control, degrees, commutators, probe):
    witnessed = {}
    pairs = {}
    with (z / "maps13").open() as f:
        for line in f:
            s, y, t, v, h, w, coords = line.split(maxsplit=6)
            a, b = (shape(s), int(y)), (shape(t), int(v))
            assert (a, b) not in pairs and (int(h), int(w)) == (cart[b], cart[a])
            pairs[a, b] = (
                (np.fromstring(coords, np.int64, sep=" ") % P)
                .astype(np.uint8)
                .reshape(cart[b], cart[a])
            )
    r.H = {}
    r.A = {}
    r.links = defaultdict(list)
    D = {}
    for b in todo:
        t, y = b
        stable = prior[t]["stable"][y] if t in prior else -1
        h = cart[b]
        parents = {}
        size = 0
        for a, w in r.H.items():
            s, m = a
            n = sum(t) - sum(s)
            if n in (1, *degrees) and y == m + (0 if n == 1 else n) and r.strip(s, t):
                parents[a] = slice(size, size + w)
                size += w
                r.links[a, n].append(b)
        if h == stable:
            for a in parents:
                if (a, b) in pairs:
                    r.A[a, b] = mm(pairs[a, b], D[a])
                else:
                    assert not cart[a]
                    r.A[a, b] = np.zeros((h, r.H[a]), np.int64)
            D[b] = np.eye(h, dtype=np.int64)
            r.H[b] = h
            continue
        if not size:
            assert h == 0 and stable <= 0
            continue
        Z = np.zeros((h, size), np.uint8)
        for a, sl in parents.items():
            if (a, b) in pairs:
                Z[:, sl] = mm(pairs[a, b], D[a])
            else:
                assert not cart[a] or not h
        B, free, k = reduce(
            b, parents, size, Z, stable, degrees, commutators, probe, control
        )
        assert rank(Z) == h
        witnessed[code(t), y] = size, k, len(free), h
        print("upper", code(t), y, size, k, len(free), h, flush=True)
        if stable >= 0:
            assert stable == len(free), (t, y, stable, len(free))
        if not free:
            for a in parents:
                r.links[a, sum(t) - sum(a[0])].remove(b)
                del r.A[a, b]
            continue
        r.H[b] = len(free)
        D[b] = Z[:, free].astype(np.int64)
        for a, sl in parents.items():
            r.A[a, b] = B[:, sl].astype(np.int64)
    return witnessed, pairs, D


if __name__ == "__main__":
    audit()
