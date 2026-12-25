"""Restrict the signed SU(3) paths to two commuting colour coordinates."""

from functools import cache
from pathlib import Path
import sys

import numpy as np

from verify import tables

if not __debug__:
    raise RuntimeError("enable assertions")


def write(directory, prime):
    tables.setup("SU3", 48, prime)
    p = prime
    b = tables.b
    length = 9
    dist = {b.I: 0}
    for k in range(12):
        for a in list(dist):
            if dist[a] == k:
                for u, _ in b.step(a):
                    dist.setdefault(u, k + 1)
    nodes = []
    for a in sorted(dist, key=lambda z: (dist[z], z)):
        if a == a[::-1]:
            nodes.extend([((a,), 1), ((a,), -1)])
        elif a > a[::-1]:
            nodes.append(((a, a[::-1]), 1))
    F = tables.adjoint_flip()

    @cache
    def lead(a, c):
        return np.hstack([b.lead(a, c, h, b.I) for h in range(len(b.high(a, c)))])

    @cache
    def flip(a, c):
        U = lead(a[::-1], c[::-1])
        Y = F @ lead(a, c) % p
        V = b.left(U) @ Y % p
        assert np.array_equal(U @ V % p, Y)
        return V

    @cache
    def edge(i, j):
        # Recover the signed basis before compressing each pair of steps.
        aa, s = nodes[i]
        cc, r = nodes[j]
        paths = [(a, c, h) for a in aa for c in cc for h in range(len(b.high(a, c)))]
        V = b.z(len(paths), len(paths))
        for col, (a, c, h) in enumerate(paths):
            for k, z in enumerate(flip(a, c)[:, h]):
                V[paths.index((a[::-1], c[::-1], k)), col] = -s * r * z
        assert np.array_equal(V @ V % p, b.ident(len(paths)))
        E = b.ker((V - b.ident(len(paths))) % p)
        assert np.array_equal(V @ E % p, E)
        return dict(zip(paths, E, strict=True)), E.shape[1]

    @cache
    def component(a, c, h, x, y):
        # The edge V_c -> V_a tensor adjoint at two specified output weights.
        # x, y, d record simple-root subtractions from the highest weights.
        u = b.invrt(b.sub(b.add(a, b.J), c))
        d = b.sub(b.add(x, y), u)
        m = len(b.wt(a, x)[0])
        n = len(b.wt(b.J, y)[0])
        k = len(b.wt(c, d)[0])
        z = np.zeros((m, n, k), np.int64)
        if not m * n * k:
            return z
        if d == b.I:
            sel, M = b.high(a, c)[h][1][x]
            assert sel == y and M.shape == (m, n)
            return M[:, :, None]
        for i, t in enumerate(b.prev(d)):
            if min(t) < 0 or len(b.wt(c, t)[0]) == 0:
                continue
            v = b.wt(c, d)[3][i]
            if not v.any():
                continue
            if x[i]:
                X = component(a, c, h, b.prev(x)[i], y)
                z += np.einsum("ij,jkl,lr->ikr", b.wt(a, x)[2][i], X, v, optimize=True)
            if y[i]:
                Y = component(a, c, h, x, b.prev(y)[i])
                z += np.einsum(
                    "kj,ijl,lr->ikr", b.wt(b.J, y)[2][i], Y, v, optimize=True
                )
        return z % p

    @cache
    def seg(i):
        offset = 0
        r = {}
        for a in nodes[i][0]:
            n = len(b.wt(a, b.invrt(a))[0])
            r[a] = slice(offset, offset + n)
            offset += n
        return offset, r

    @cache
    def M(i, j, h):
        q = b.z(2, seg(i)[0], seg(j)[0])
        for (a, c, v), f in edge(i, j)[0].items():
            if not f[h]:
                continue
            g = component(a, c, v, b.invrt(a), b.invrt(b.J))
            q[:, seg(i)[1][a], seg(j)[1][c]] += f[h] * g.transpose((1, 0, 2))
        return q % p

    depth = [dist[v[0]] for v, _ in nodes]
    needed = []
    out = []
    checks = 0
    with (directory / "table").open() as stream:

        def row():
            return list(map(int, next(stream).split()))

        assert row() == [24, p, 1, 3, len(nodes)]
        for i in range(len(nodes)):
            _, d, count = row()
            assert d == depth[i]
            nxt = []
            for _ in range(count):
                j, h, w, *t = row()
                assert len(t) == w
                nxt.append((j, h))
                if d + depth[j] + 1 <= length:
                    assert w == edge(i, j)[1] and 0 <= h < w
                    needed.append((i, j, h))
            out.append(nxt)
        while True:
            raw = row()
            if raw == [-1]:
                break
            i, k, n, h, *entries = raw
            if depth[i] + depth[k] + 2 > length:
                continue
            paths = [(j, r, s) for j, r in out[i] for v, s in out[j] if v == k]
            assert len(paths) == n
            A = np.array(entries, dtype=np.int64).reshape(n, n + h)
            for q, w in [(0, 0), (1, 0), (0, 1), (1, 1)]:

                def pair(x, y):
                    return (
                        np.stack(
                            [
                                (M(i, j, r)[x] @ M(j, k, s)[y]).ravel()
                                for j, r, s in paths
                            ],
                            axis=1,
                        )
                        % p
                    )

                z = pair(q, w) @ A % p
                assert np.array_equal(pair(w, q), z[:, :n])
                assert not z[:, n:].any()
                checks += 1
    assert checks > 0
    with (directory / f"z.{p}").open("w") as f:
        print(p, len(nodes), *[seg(i)[0] for i in range(len(nodes))], file=f)
        for i, j, h in needed:
            print(i, j, h, *M(i, j, h).ravel(), file=f)
    print("zero weight", p, len(needed), "exchange and bracket tests", checks)


if __name__ == "__main__":
    write(Path.cwd(), int(sys.argv[1]))
