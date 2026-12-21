"""Reconstruct the stable cohomology multiplication and check the last relations."""

from pathlib import Path
from collections import defaultdict
from itertools import product
import json
import sys
from hashlib import sha256
import numpy as np

from primary import (
    rows,
    cartan,
    shape,
    degree,
    inside,
    parents,
    candidates,
    scope,
    ROOT,
    code,
)

sys.path.insert(0, str(ROOT.parent / "su3_window_20261221"))
from level35 import relations as op

if not __debug__:
    raise RuntimeError("enable assertions")
P = int(sys.argv[1])
assert P in (251, 239)
op.P = P
rank = lambda m: op.flint(m).rank() if m.size else 0
nodes = scope()
keys = candidates()
H = {(shape(s), y): cartan.get((s, y), 0) for s, y in nodes}
A = {}
links = defaultdict(list)


def input_maps():
    actual = {}
    for line in Path("routes").read_text().splitlines():
        x = json.loads(line)
        actual[code(x["t"]), x["Y"]] = x["cartan"]
    for node in nodes:
        assert actual.get(node, 0) == cartan.get(node, 0)
    for line in Path("operations").read_text().splitlines():
        s, m, t, h, i, j, v = line.split(" ", 6)
        a = shape(s), int(m)
        b = shape(t), int(h)
        assert (H[b], H[a]) == (int(i), int(j)) and (a, b) not in A
        A[a, b] = np.fromstring(v, dtype=np.int64, sep=" ").reshape((H[b], H[a])) % P
    n = len(A)
    for t, y in sorted(nodes):
        h = shape(t), y
        for s, m, _ in parents(t, y):
            g = shape(s), m
            if (g, h) not in A:
                assert not H[g] or not H[h], (g, h)
                A[g, h] = np.zeros((H[h], H[g]), np.int64)
            links[g, degree(t) - degree(s)].append(h)
    assert sum(map(len, links.values())) == len(A)
    print("nodes, nonempty maps, all maps", len(nodes), n, len(A), flush=True)
    op.H = H
    op.A = A


def relations(t, y, end, Z):
    h = rows[t]["stable"][y]
    width = Z.shape[1]
    op.end = end
    op.offset = width
    op.paths.cache_clear()
    op.links = defaultdict(
        list, {k: [b for b in v if inside(b[0], end[0])] for k, v in links.items()}
    )
    pair = [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    words = [(1,) * n + (i, j) for n in (1, 2, 3) for i, j in product([2, 3], repeat=2)]
    if P == 239:
        pair.reverse()
        words = [
            (1,) * n + (i, j) for n in (1, 2, 3) for i, j in product([3, 2], repeat=2)
        ]
    mat = np.zeros((width, 0), np.int64)
    for key in pair + words:
        if width - mat.shape[1] == h:
            break
        raw = []
        for s in sorted(H, reverse=P == 239):
            if (
                not H[s]
                or sum(s[0]) + sum(key) != degree(t)
                or s[1] + sum(x for x in key if x != 1) != y
                or not inside(s[0], end[0])
            ):
                continue
            X = op.generators(s, key).transpose(1, 0, 2).reshape(width, -1)
            X = X[:, np.any(X, axis=0)]
            if X.size:
                assert not (Z @ X % P).any(), (s, key)
                raw.append(X)
            op.paths.cache_clear()
        if not raw:
            continue
        row, nr = op.flint(np.hstack([mat] + raw).T).rref()
        if nr != mat.shape[1]:
            print(" ", key, "remaining", width - nr, flush=True)
        mat = np.array(row.tolist()[:nr], dtype=np.int64).reshape(nr, width).T
        assert width - nr >= h
    defect = width - mat.shape[1] - h
    print(
        "end",
        t,
        y,
        "columns, independent relations, finite, slack",
        width,
        mat.shape[1],
        h,
        defect,
        flush=True,
    )
    assert defect == int((t, y) == ("CCCBBB", 10))
    return mat


def step(t, y):
    end = shape(t), y
    par = [(shape(s), m) for s, m, _ in parents(t, y)]
    h = rows[t]["stable"][y]
    width = sum(H[g] for g in par)
    if not width:
        assert (t, y) in [("B", 2), ("C", 3)] and H[end] == h == 1
        return
    Z = np.hstack([A[g, end] for g in par])
    assert Z.shape == (H[end], width) and rank(Z) == H[end]
    if H[end] == h and (t, y) not in keys:
        return
    print(t, y, "diagonal", H[end], "finite", h, "columns", width, flush=True)
    pos = 0
    for g in par:
        w = np.zeros((width, H[g]), np.int64)
        w[pos : pos + H[g]] = np.eye(H[g], dtype=np.int64)
        A[g, end] = w
        pos += H[g]
    M = relations(t, y, end, Z)
    D = Z
    if H[end] < h:
        Q, L = op.flint(M.T).nullspace()
        assert L == h
        R = np.array(Q.tolist(), np.int64)[:, :L].T
        for v in R if P == 251 else reversed(R):
            C = np.vstack((D, v))
            if rank(C) > len(D):
                D = C
            if len(D) == h:
                break
    assert len(D) == h and not (D @ M % P).any()
    print(
        "relation and quotient digests",
        *(sha256(k.astype(np.uint8).tobytes()).hexdigest() for k in (M, D)),
        flush=True,
    )
    for g, b in list(A):
        if g == end:
            A[g, b] = np.pad(A[g, b], ((0, 0), (0, h - H[end])))
    H[end] = h
    for g in par:
        A[g, end] = D @ A[g, end] % P
    op.paths.cache_clear()


if __name__ == "__main__":
    input_maps()
    for s, y in sorted(nodes, key=lambda x: (degree(x[0]), x)):
        step(s, y)
    assert all(H[shape(t), y] == rows[t]["stable"][y] for t, y in nodes)
    print("verified", P)
