"""Read R-007 and decompose literal traces through length five, with both initial signs."""

from fractions import Fraction
from pathlib import Path
import json
import zipfile
import hashlib
import numpy as np


def curves(path, k, z):
    # The two signs of the adjoint are 2 and 3. The unit signs are 0 and 1.
    i = path[-1]
    if not k:
        if i < 2:
            yield tuple(path), z
    elif i < 2:
        yield from curves(path + [3 - i], k - 1, z)
    else:
        yield from curves(path + [3 - i], k - 1, z if k == 1 else z / 3)
        yield from curves(path + [i], k - 1, -z / 2)
        yield from curves(path + [5 - i], k - 1, z / 6)


def extension(prime):
    local = {}
    with open("strings") as f:
        for line in f:
            m, *u, z = line.split()
            local[tuple(map(int, u))] = Fraction(z)
    with open("strings", "w") as f:
        for i in (0, 1):
            for k in range(2, 8):
                for path, z in curves([i], k, Fraction(1)):
                    if prime:
                        z = z.numerator * pow(z.denominator, -1, prime) % prime
                    if k <= 5:
                        assert local[path] == z
                    print(k, *path, z, file=f)


def traces(b, nodes, edge, outgoing, P, a, dual):
    allowed = [i for i, (weights, _) in enumerate(nodes) if weights in ((b.I,), (b.J,))]
    assert len(allowed) == 4

    def size(i):
        return 1 if i < 2 else 8

    blocks = {}
    for i in allowed:
        for j in allowed:
            e, m = edge(i, j)
            if not m:
                continue
            assert m == 1
            X = b.z(size(j), size(i), 8)
            for (nu, x, edge_index), v in e.items():
                if not v[0]:
                    continue
                for w, (d, f) in b.high(nu, x)[edge_index][1].items():
                    r = b.wd[w] if size(i) > 1 else [0]
                    X[0][np.ix_(r, b.wd[d])] += v[0] * f
            X %= P
            if size(j) > 1:
                for x in b.adj:
                    if x == b.I:
                        continue
                    for u, d in enumerate(b.prev(x)):
                        if d not in b.wd:
                            continue
                        B = b.Fadj[u]
                        Y = X[b.wd[d]]
                        W = Y @ B.T
                        if size(i) > 1:
                            W += B @ Y
                        X[b.wd[x]] += (
                            b.adj[x][3][u].T @ W.reshape(len(Y), -1)
                        ).reshape(len(b.wd[x]), size(i), 8)
                    X[b.wd[x]] %= P
            blocks[i, j] = (X @ dual) % P
    with open("strings", "w") as out:
        for source in (0, 1):
            M = np.eye(3, dtype=np.int64)[None, ...]
            state = {(source,): np.ones((1, 1), np.int64)}
            for k in range(1, 6):
                M = (M[:, None] @ a[None]).reshape(-1, 3, 3) % P
                state = {
                    w + (j,): (value.T @ B).reshape(size(j), -1) % P
                    for w, value in state.items()
                    for (i, j), B in blocks.items()
                    if w[-1] == i
                }
                if k == 1:
                    continue
                keys = [w for w in state if w[-1] < 2]
                A = np.vstack([state[w] for w in keys]).T
                goal = np.trace(M, axis1=1, axis2=2) % P
                x = b.left(A) @ goal % P
                assert not ((A @ x - goal) % P).any()
                print(source, k, len(keys), int(np.count_nonzero(x)))
                for path, c in zip(keys, x):
                    if c:
                        print(k, *path, c, file=out)
    extension(P)
    read_source(P)


def read_source(P):
    path = (
        Path(__file__).resolve().parent.parent.parent
        / "nonperturbative-lift/contributions/dot-r007-exact-input/phase34-public-q0-q1-replay.zip"
    )
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "1f2d7e10b7e25ad5cd2f0213f577566f636e92343f25f32334a1eada58e38fa4"
    )
    with zipfile.ZipFile(path) as archive:
        blob = archive.read("q0-certificate/source/dmk_o330_hw.json")
    assert (
        hashlib.sha256(blob).hexdigest()
        == "8bee15e4f741312ca2c05e711b6aec8afcd69fe47dddf78e7671a05f5bab9f34"
    )
    raw = json.loads(blob)["terms"]
    assert len(raw) == 6139
    with open("native", "w") as out:
        for value, words in raw:
            z = 630 * Fraction(value)
            assert z.denominator == 1 and abs(z) <= 28350
            print(
                z,
                "".join(map(str, sum(words, []))),
                "".join(map(str, map(len, words))),
                file=out,
            )
    with open("source", "w") as out:
        for value, words in raw:
            r = Fraction(value)
            z = r.numerator * pow(r.denominator, -1, P) % P if P else r
            w = sum(words, [])
            assert len(w) == 10 and all(0 <= c < 6 for c in w)
            x = [i for i in w if i < 3]
            assert len(x) == 5
            for i in w:
                if i < 3:
                    continue
                x.extend(j for j in range(3) if j != i - 3)
                if i == 4:
                    z = -z
            assert tuple(x.count(j) for j in range(3)) == (7, 4, 4)
            print(
                z,
                "".join(map(str, x)),
                "".join("1" if i >= 3 else "0" for i in w),
                "".join(str(len(t)) for t in words),
                file=out,
            )
