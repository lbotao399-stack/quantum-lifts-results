"""Reconstruct the three first maps with the Python Taylor paths and FLINT."""

from collections import Counter
from functools import cache
from pathlib import Path
from tempfile import TemporaryDirectory
import sys, types, os, subprocess, hashlib
import numpy as np

here = Path(__file__).resolve().parent
old = here.parent / "g2_d2_20261219"


def check(tmp):
    import adj as b
    import racah as c

    p = b.P
    # Any intermediate highest weight must reach the unit on the other
    # side with at most cap minus the used number of adjoint factors.
    cap = 13 if c.kind == "F4" else 11
    dist = c.layers(cap)

    @cache
    def edges(n):
        if not n:
            return {b.I: 1}
        r = Counter()
        for a, m in edges(n - 1).items():
            for u, _ in c.step(a):
                if dist.get(u, cap + 1) <= cap - n:
                    r[u] += m
        return dict(r)

    c.edges = edges
    c.local = cache(c.local)
    sys.modules["colour"] = c
    sys.path.insert(0, str(old))
    import characters

    @cache
    def irr(w, k):
        if not k:
            return int(w == b.I)
        if dist.get(w, cap + 1) > min(sum(k), cap - sum(k)):
            return 0
        return sum(m * irr(x, k[1:]) for x, m in b.moves(w, k[0]))

    characters.irr = lambda w, k: irr(tuple(v - 1 for v in w), k)
    field = types.ModuleType("field")
    field.dir1 = Path(tmp)
    field.zeros = lambda *s: np.zeros(s, dtype="d")
    field.eye = lambda n: np.eye(n)
    field.con = lambda x: np.asarray(x, dtype="d")
    field.centre = lambda x: (
        (np.asarray(x, dtype=np.int64) + p // 2) % p - p // 2
    ).astype("d")
    field.invf = lambda X: field.centre(b.inverse(X))
    field.kernel = lambda X: field.centre(b.ker(X))

    def product(a, c):
        # Each matrix is integral. Bound the absolute dot sum before
        # the exact binary64 product and centre a small panel at a time.
        if not a.size or not c.size:
            return np.zeros((a.shape[0], c.shape[1]))
        assert int(np.max(np.abs(a))) * int(np.max(np.abs(c))) * a.shape[1] < 2**53
        d = np.empty((a.shape[0], c.shape[1]), dtype="d")
        for i in range(0, len(a), 512):
            d[i : i + 512] = field.centre(a[i : i + 512].astype("d") @ c)
        return d

    def pivots(X, all=False):
        q = b.pivs(X)
        r = b.pivs(X[q].T)
        return None, q, r

    field.mm = product
    field.rr = pivots
    sys.modules["field"] = field
    import young

    # A rank-four label has four entries. Cache only requested
    # final corners, using the Python split and dual branch functions.
    @young.bounded
    def one(t, b, j):
        q = field.dir1 / (
            "p"
            + "".join(chr(i + 64) for i in t)
            + "-"
            + "-".join(map(str, b))
            + "-"
            + str(j)
            + ".npz"
        )
        m, h = young.pathidx(young.drop(t, j), b)
        if q.is_file():
            with np.load(q) as f:
                return h, m, f["E"], f["D"]
        i = min(young.corners(t), key=lambda v: (young.cost(t, b, v), -v))
        if j == i:
            k, E, D = young.first(t, b)
            assert k == j
        else:
            _, _, e, d = one(t, b, i)
            x = young.inv(young.cont(t, i) - young.cont(t, j))
            E = young.scale(product(young.pair(t, b, i, j), e), young.inv(1 + x))
            D = young.scale(product(d, young.pair(t, b, j, i)), young.inv(1 - x))
        n = young.dim(t, b)
        assert E.shape == (m, n) and np.array_equal(product(D, E), field.eye(n))
        E, D = E.astype(np.int8), D.astype(np.int8)
        np.savez(q, E=E, D=D)
        return h, m, E, D

    young.one = one
    import first_order as ordered

    ordered.cas = cache(
        lambda a: sum((v + 2) * w * l for v, w, l in zip(a, b.invrt(a), b.length))
    )

    def split(t, y):
        n, s = young.whole(t, y)
        m, r = young.whole(t, y + 1)
        M = np.zeros((m, n), dtype=np.int64)
        for w, f in s.items():
            for v in young.qlinks(w):
                if v not in r:
                    continue
                for x, z, k, A, B in young.packet(t, w, v):
                    cell = M[r[v], f][x, z]
                    cell[:] = (
                        cell + int(k) * np.kron(A.astype("i"), B.astype("i"))
                    ) % p
        return M

    def shape(t):
        return tuple(ord(a) - 64 for a in t)

    tasks = (
        [("CCC", "BBBB", 2, 1, 0), ("CCCB", "BBBBB", 1, 1, 1)]
        if c.kind == "D4"
        else [("GCC", "FBBB", 5, 2, 1)]
    )
    for src, dst, h, k, r in tasks:
        a = shape(src)
        t = shape(dst)
        y = sum(t)
        B = split(a, y - 1)
        print("incoming", c.kind, p, src, B.shape, flush=True)
        D = split(a, y)
        T = split(t, y - 1)
        print("outgoing", D.shape, "target input", T.shape, flush=True)
        assert not ((D @ B) % p).any()
        K = b.ker(D)
        mat = np.hstack([B, K])
        piv = b.pivs(mat.T)
        add = [i for i in piv if i >= B.shape[1]]
        assert len(add) == h and len(piv) == K.shape[1]
        X = mat[:, add]
        Y = np.hstack(
            [
                ordered.ang(a, 1, field.centre(X[:, j : j + 1]), t)[:, :1]
                for j in range(h)
            ]
        )
        r0 = b.fm(T).rank()
        r1 = b.fm(np.hstack([T, Y])).rank()
        print(
            c.kind,
            p,
            src,
            dst,
            "source",
            D.shape[1],
            len(piv) - h,
            D.shape[1] - len(piv),
            h,
            "target",
            T.shape[0],
            r0,
            r1,
            k,
            "rank",
            r1 - r0,
            flush=True,
        )
        assert r0 + k == len(T) and r1 - r0 == r


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    if len(sys.argv) == 1:
        for f in [
            Path(__file__),
            *(old / m for m in ["characters.py", "young.py", "first_order.py"]),
        ]:
            print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name, flush=True)
        for root in ("D4", "F4"):
            for p in (251, 239):
                env = dict(
                    os.environ,
                    PRIME=str(p),
                    ROOTS=root,
                    OPENBLAS_NUM_THREADS="1",
                    VECLIB_MAXIMUM_THREADS="1",
                    OMP_NUM_THREADS="1",
                )
                subprocess.run(
                    [sys.executable, "-B", __file__, "one"], env=env, check=True
                )
    else:
        with TemporaryDirectory() as tmp:
            check(tmp)
