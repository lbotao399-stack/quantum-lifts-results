"""Upper bound on the full image, including six hidden Cartan kernels."""

from collections import defaultdict
import gzip
import json

import numpy as np
from level35 import relations as r
from window import code, shape

P = 251
EXPECTED = {
    ("DDD", 9): (5, 4, 0),
    ("EDD", 9): (13, 12, 0),
    ("EED", 9): (9, 7, 1),
    ("EEE", 10): (5, 4, 0),
    ("FEE", 10): (12, 10, 1),
    ("FFE", 10): (7, 5, 1),
    ("GFF", 12): (15, 14, 0),
}


def generate(end, count):
    # Last-operation labels are rows. Each commutator supplies one or
    # more columns after projection of the new Taylor slots.
    r.end = end
    r.offset = count
    r.paths.cache_clear()
    cols = []
    pairs = [(1, 1), (2, 2), (2, 3), (3, 3), (1, 2), (1, 3)]
    for key in pairs + [
        (1,) * k + (i, j) for k in range(1, 4) for i in (2, 3) for j in (2, 3)
    ]:
        for s, y in r.H:
            if (
                sum(s) + sum(key) != sum(end[0])
                or y + sum(q for q in key if q > 1) != end[1]
            ):
                continue
            if len(s) > len(end[0]) or not all(i <= j for i, j in zip(s, end[0])):
                continue
            X = r.generators((s, y), key).transpose(1, 0, 2).reshape(count, -1)
            X = X[:, np.any(X, axis=0)]
            if X.size:
                cols.append(X)
    T = np.hstack([np.zeros((count, 0), np.int64)] + cols)
    G, k = r.flint(T.T).rref()
    U = np.array(G.tolist(), np.int64).reshape(T.shape[1], count)[:k]
    v = np.argmax(U != 0, axis=1)
    free = [i for i in range(count) if i not in v]
    B = np.zeros((len(free), count), np.int64)
    B[:, free] = np.eye(len(free), dtype=np.int64)
    B[:, v] = -U[:, free].T % P
    assert not np.any((B @ T) % P)
    return B, free, k, T


def test(d, previous):
    target = shape("GFF"), 12
    known = {tuple(x["t"]): x for x in json.load(gzip.open(previous))}
    cart = {}
    pairs = {}
    for ln in (d / "lower").read_text().splitlines():
        s, y, n = ln.split()
        cart[shape(s), int(y)] = int(n)
    for ln in (d / "maps.txt").read_text().splitlines():
        s, y, t, z, m, n, *u = ln.split()
        a, b = (shape(s), int(y)), (shape(t), int(z))
        assert (a, b) not in pairs and (int(m), int(n)) == (cart[b], cart[a])
        pairs[a, b] = np.array(u, np.int64).reshape(int(m), int(n)) % P
    r.H = {}
    r.A = {}
    r.links = defaultdict(list)
    D = {}
    todo = {target}
    while True:
        count = len(todo)
        for t, y in list(todo):
            for u, z in known.items():
                n = sum(t) - sum(u)
                m = y - (0 if n == 1 else n)
                if (
                    n in (1, 2, 3)
                    and 2 <= m <= sum(u)
                    and r.strip(u, t)
                    and z["stable"][m]
                ):
                    todo.add((u, m))
        if count == len(todo):
            break
    assert len(todo) == 244 and cart[shape("GFE"), 12] == 1
    checked = {}
    for b in sorted(todo, key=lambda h: (sum(h[0]), h)):
        t, y = b
        stable = known[t]["stable"][y] if t in known else -1
        h = cart.get(b, 0)
        parents = {}
        size = 0
        for a, w in r.H.items():
            s, m = a
            n = sum(t) - sum(s)
            if n in (1, 2, 3) and y == m + (0 if n == 1 else n) and r.strip(s, t):
                parents[a] = slice(size, size + w)
                size += w
                r.links[a, n].append(b)
        # In a diagonally faithful type the columns use the Cartan basis.
        if h == stable:
            for a in parents:
                if (a, b) in pairs:
                    r.A[a, b] = pairs[a, b] @ D[a] % P
                else:
                    assert not cart.get(a, 0)
                    r.A[a, b] = np.zeros((h, r.H[a]), np.int64)
            D[b] = np.eye(h, dtype=np.int64)
            r.H[b] = h
            continue
        # Else recover an actual product basis from relations, retaining
        # one extra coordinate beyond the restriction in each lower type.
        Z = np.zeros((h, size), np.int64)
        for a, sl in parents.items():
            r.A[a, b] = np.eye(size, dtype=np.int64)[:, sl]
            if (a, b) in pairs:
                Z[:, sl] = pairs[a, b] @ D[a] % P
            else:
                assert h == 0 or not cart.get(a, 0)
        B, free, k, M = generate(b, size)
        assert not np.any((Z @ M) % P) and r.flint(Z).rank() == h
        checked[code(t), y] = (size, k, h)
        assert checked[code(t), y] == EXPECTED[code(t), y]
        print(
            code(t), y, "last", size, "relations", k, "bound", len(free), "diagonal", h
        )
        assert len(free) == stable or b == target
        r.H[b] = len(free)
        D[b] = Z[:, free]
        for a, sl in parents.items():
            r.A[a, b] = B[:, sl]
    assert checked == EXPECTED and r.H[target] == 1
    print("verified product spaces", len(todo))
