"""Last-step relations on the two nine-letter product spaces."""

import sys
import gzip
import json
from pathlib import Path
from collections import defaultdict
from functools import cache
import numpy as np
from flint import nmod_mat
import hashlib

if not __debug__:
    raise RuntimeError("enable assertions")

P = 251


def shape(s):
    return tuple(ord(x) - 64 for x in s)


sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import window  # noqa: E402
from level35.parents import horizontal as strip  # noqa: E402



def admissible(t, y):
    return (
        2 <= y <= 9
        and sum(t) - y <= 7
        and len(t) <= len(end[0])
        and all(i <= j for i, j in zip(t, end[0]))
    )


def registered(previous):
    with gzip.open(previous, "rt") as f:
        rows = {tuple(v["t"]): v for v in json.load(f)}
    h = {}
    for line in Path("lower").read_text().splitlines():
        s, y, n = line.split()
        t, y, n = shape(s), int(y), int(n)
        if admissible(t, y) and n:
            assert (t, y) not in h
            h[t, y] = n
    for t, r in rows.items():
        for y, z in enumerate(r["stable"]):
            if admissible(t, y):
                assert z == h.get((t, y), 0), (t, y, z, h.get((t, y), 0))
    assert all(t in rows or t == end[0] for t, y in h)
    assert end in h
    return h


def read(name, previous):
    A = {}
    H = registered(previous)
    for line in open(name):
        s, y, t, z, m, n, *v = line.split()
        a = shape(s), int(y)
        b = shape(t), int(z)
        if not admissible(*b):
            continue
        assert a in H and b in H and (a, b) not in A
        mat = np.array(v, dtype=np.int64).reshape(int(m), int(n)) % P
        A[a, b] = mat
        for key, dim in ((a, int(n)), (b, int(m))):
            assert H[key] == dim
    expected = set()
    for u, m in H:
        for t, y in H:
            k = sum(t) - sum(u)
            if k in (1, 2, 3) and y == m + (k if k > 1 else 0) and strip(u, t):
                expected.add(((u, m), (t, y)))
    assert set(A) == expected
    return A, H


def wt(s, i):
    return s[i] if i < len(s) else 0


def grow(s, i):
    p = list(s) + ([0] if i == len(s) else [])
    p[i] += 1
    return tuple(p)


@cache
def tabs(s, t):
    if s == t:
        return ((),)
    return tuple(
        (i,) + q
        for i in range(len(t))
        if wt(s, i) < t[i] and (i == 0 or wt(s, i) < wt(s, i - 1))
        for q in tabs(grow(s, i), t)
    )


def content(s, q):
    p = list(s) + [0] * 10
    vals = []
    for k in q:
        vals.append(p[k] - k)
        p[k] += 1
    return vals


@cache
def swaps(s, t, i):
    choices = tabs(s, t)
    diag = []
    off = []
    adj = []
    ids = {v: k for k, v in enumerate(choices)}
    for j, q in enumerate(choices):
        pos = content(s, q)
        d = pos[i + 1] - pos[i]
        inv = pow(d, -1, P)
        diag.append(inv)
        r = q[:i] + q[i : i + 2][::-1] + q[i + 2 :]
        if abs(d) == 1:
            off.append(0)
            adj.append(j)
        else:
            off.append(1 - inv)
            adj.append(ids[r])
    return tuple(np.array(k, dtype=np.int64).reshape(-1, 1, 1) for k in (diag, off)) + (
        np.array(adj),
    )


def swap(X, s, t, i):
    d, o, r = swaps(s, t, i)
    return (X * d + X[r] * o) % P


@cache
def horizontal(s, t):
    # All covector entries of a horizontal strip are one.
    assert len(s) <= len(t) and all(
        w >= x >= v for w, x, v in zip(t, s + (0,) * len(t), t[1:] + (0,))
    )
    return {w: 1 for w in tabs(s, t)}


@cache
def paths(source, word):
    if not word:
        return {source: {(): np.eye(H[source], dtype=np.int64)}}
    d = word[-1]
    out = defaultdict(dict)
    for a, prev in paths(source, word[:-1]).items():
        for b in links[a, d]:
            for w, M in prev.items():
                z = A[a, b] @ M % P
                for q, f in horizontal(a[0], b[0]).items():
                    out[b][w + q] = z * f % P
    return out


def action(source, word):
    t = source[0]
    z = np.zeros((len(tabs(t, end[0])), offset, H[source]), dtype=np.int64)
    p = paths(source, tuple(word)).get(end, {})
    for i, q in enumerate(tabs(t, end[0])):
        if q in p:
            z[i] = p[q]
    return z


def reorder(X, s, order):
    order = list(order)
    for j in range(len(order)):
        i = order.index(j)
        while i > j:
            X = swap(X, s, end[0], i - 1)
            order[i], order[i - 1] = order[i - 1], order[i]
            i -= 1
    return X


def act(source, key, sequence):
    word = [key[i] for i in sequence]
    x = action(source, word)
    order = [j for i in sequence for j in range(sum(key[:i]), sum(key[: i + 1]))]
    return reorder(x, source[0], order)


def generators(source, key):
    # Words are in execution order.
    t = source[0]
    if len(key) == 2:
        a, b = key
        x = act(source, key, (0, 1))
        y = act(source, key, (1, 0))
        if a == 1 and b != 1:
            h = x - y
            # symmetrize all the b+1 new labels on the commutator
            z = h
            for i in range(b):
                h = swap(h, t, end[0], i)
                z = z + h
            return z % P
        return (x + (1 if a == 1 else -1) * y) % P
    n = len(key) - 2
    assert n in (1, 2, 3) and key[:n] == (1,) * n
    assert all(j in (2, 3) for j in key[n:])
    # Start with multiplication. Each translation is odd, and a
    # bracket with an odd operator therefore uses the plus sign.
    words = {(n,): 1}
    for j in range(n - 1, -1, -1):
        next_words = {}
        for w, z in words.items():
            next_words[w + (j,)] = z
            next_words[(j,) + w] = -z * (-1) ** (n - 1 - j)
        words = next_words
    # The outermost multiplication is even.
    z = 0
    for w, q in words.items():
        z += q * (act(source, key, w + (n + 1,)) - act(source, key, (n + 1,) + w))
    return z % P


def flint(X):
    return nmod_mat(X.shape[0], X.shape[1], list(map(int, X.ravel())), P)


def run():
    assert flint(Z).rank() == Z.shape[0]
    cols = np.zeros((offset, 0), dtype=np.int64)
    rank = 0
    pairs = [(1, 1), (2, 2), (2, 3), (1, 2), (1, 3)]
    for key in pairs + [
        (1,) * k + (i, j) for k in (1, 2, 3) for i in (2, 3) for j in (2, 3)
    ]:
        if rank + Z.shape[0] == offset:
            break
        group = []
        for s, y in sorted(H):
            if (
                sum(s) + sum(key) != sum(end[0])
                or y + sum(x for x in key if x > 1) != 9
            ):
                continue
            if len(s) > len(end[0]) or any(i > j for i, j in zip(s, end[0])):
                continue
            W = generators((s, y), key).transpose(1, 0, 2).reshape(offset, -1)
            W = W[:, np.any(W, axis=0)]
            if W.size:
                assert not (Z @ W % P).any()
                group.append(W)
        if not group:
            continue
        own = np.hstack(group)
        cols = np.hstack([cols, own])
        rank = flint(cols).rank()

        print(key, own.shape, cols.shape, rank, flush=True)
        paths.cache_clear()
    assert offset == flint(cols).rank() + flint(Z).rank()
    print("bound =", offset - rank)
    print(
        "Cartan and relation matrices SHA256",
        *(hashlib.sha256(a.astype(np.uint8).tobytes()).hexdigest() for a in (Z, cols)),
    )


def verify(name, previous, dimensions):
    global end, A, H, offset, Z, links
    end = shape(name), 9
    paths.cache_clear()
    # Keep the last operation formal. All strictly earlier maps use the
    # independently certified Cartan coordinates on their stable images.
    A, H = read("maps.txt", previous)
    B = {}
    offset = 0
    for a, b in A:
        if b == end:
            B[a] = slice(offset, offset + H[a])
            offset += H[a]
    Z = np.hstack([A[k, end] for k in B])
    assert Z.shape == dimensions
    print(name, Z.shape)
    for a in B:
        M = np.zeros((offset, H[a]), dtype=np.int64)
        M[B[a]] = np.eye(H[a], dtype=np.int64)
        A[a, end] = M


    links = defaultdict(list)
    for a, b in A:
        k = sum(b[0]) - sum(a[0])
        links[a, k].append(b)
    run()


if __name__ == "__main__":
    cases = {"CBBBBAAA": (3, 13), "DCCBBA": (194, 497)}
    verify(sys.argv[1], window.HERE / "level34/data/su3-34.json.gz", cases[sys.argv[1]])
