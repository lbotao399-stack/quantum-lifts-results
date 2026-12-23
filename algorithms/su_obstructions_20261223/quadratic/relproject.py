"""Incremental projection of last-operation relations."""

from functools import cache
from itertools import product
import numpy as np
from level35 import relations as r

P = 251


def mm(A, B):
    if A.size == 0 or B.size == 0 or min(A.shape[0], B.shape[1], A.shape[1]) < 2:
        return A @ B % P
    assert A.shape[1] < 100000 and A.shape[1] * (P - 1) ** 2 < 2**53
    assert A.min() >= 0 and A.max() < P and B.min() >= 0 and B.max() < P
    return (A.astype(float) @ B.astype(float)).astype(np.int64) % P


def pivot(T):
    n = T.shape[0]
    G, k = r.flint(T.T).rref()
    if not k:
        return np.eye(n, dtype=np.int64), list(range(n))
    U = np.asarray(G.tolist(), np.int64)[:k]
    v = np.argmax(U != 0, axis=1)
    free = [i for i in range(n) if i not in v]
    B = np.zeros((len(free), n), np.int64)
    B[:, free] = np.eye(len(free), dtype=np.int64)
    B[:, v] = -U[:, free].T % P
    assert not mm(B, T).any()
    return B, free


def transpose(C, s, i):
    d, b, z = r.swaps(s, r.end[0], i)
    return (C * d.reshape(1, -1) + C[:, z] * b.reshape(-1)[z]) % P


def order(key, seq):
    a = [i for j in seq for i in range(sum(key[:j]), sum(key[: j + 1]))]
    q = []
    for j in range(len(a)):
        i = a.index(j)
        while i > j:
            q.append(i - 1)
            a[i], a[i - 1] = a[i - 1], a[i]
            i -= 1
    return q


def sample(source, key, W):
    # Contract the tableau index before building any last-operation arrays.
    s = source[0]
    tab = r.tabs(s, r.end[0])
    assert len(tab) == W.shape[1]

    @cache
    def expansion(word):
        out = []

        def walk(a, w, M, starts):
            if not w:
                if a == r.end:
                    out.append((np.array(starts), M))
                return
            j = w[0]
            for b in r.links[a, j]:
                if len(b[0]) > len(r.end[0]) or any(
                    i > k for i, k in zip(b[0], r.end[0])
                ):
                    continue
                if b[1] > r.end[1] or (len(w) == 1 and b != r.end):
                    continue
                # Keep all paths of this horizontal strip with coefficient one.
                labels = r.tabs(a[0], b[0])
                extended = []
                for first in starts:
                    for q in labels:
                        extended.append(first + q)
                if not extended:
                    continue
                if len(w) > 1:
                    walk(b, w[1:], mm(r.A[a, b], M), extended)
                else:
                    out.append(
                        (np.array([ordinals[t] for t in extended]), mm(r.A[a, b], M))
                    )

        ordinals = {t: i for i, t in enumerate(tab)}
        walk(source, word, np.eye(r.H[source], dtype=np.int64), [()])
        return out

    def get(seq, C):
        word = tuple(key[j] for j in seq)
        for i in reversed(order(key, seq)):
            C = transpose(C, s, i)
        out = np.zeros((C.shape[0], r.offset, r.H[source]), np.int64)
        for k, M in expansion(word):
            out += C[:, k].sum(axis=1)[:, None, None] * M
        return out % P

    if len(key) == 2:
        a, b = key
        if a == 1 and b != 1:
            D = W.copy()
            for i in range(b):
                C = W
                for j in range(i, -1, -1):
                    C = transpose(C, s, j)
                D += C
            return (get((0, 1), D) - get((1, 0), D)) % P
        return (get((0, 1), W) + (1 if a == 1 else -1) * get((1, 0), W)) % P
    n = len(key) - 2
    words = {(n,): 1}
    for j in range(n - 1, -1, -1):
        temp = {}
        for w, q in words.items():
            temp[w + (j,)] = q
            temp[(j,) + w] = -q * (-1) ** (n - 1 - j)
        words = temp
    z = 0
    for w, q in words.items():
        z += q * (get(w + (n + 1,), W) - get((n + 1,) + w, W))
    return z % P


def reduce(b, size, Z, stable, probe=5, control=False):
    r.end = b
    r.paths.cache_clear()
    full = np.eye(size, dtype=np.int64)
    labels = list(range(size))
    rng = np.random.default_rng(19)
    expected = max(stable, Z.shape[0])
    words = [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)] + [
        (1,) * k + (i, j) for k in (1, 2, 3) for i, j in product((2, 3), repeat=2)
    ]
    incoming = [(a, h) for a, h in r.A if h == b]
    for key in words:
        if len(labels) == expected:
            break
        u = sum(key)
        y = b[1] - sum(i for i in key if i != 1)
        for src in r.H:
            if len(labels) == expected:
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
            M = sample(src, key, W)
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
            U, v = pivot(A)
            if len(v) == len(labels):
                continue
            labels = [labels[j] for j in v]
            assert len(labels) >= expected, (b, key, len(labels), expected)
            full = mm(U, full)
            for a in incoming:
                r.A[a] = mm(U, r.A[a])
    assert np.array_equal(full[:, labels], np.eye(len(labels), dtype=np.int64))
    assert np.array_equal(mm(Z[:, labels], full), Z)
    return full, labels, size - len(labels)
