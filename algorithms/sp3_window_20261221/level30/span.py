"""Constant marked relations on the downward closure of every possible shift through level 30."""

from collections import Counter
from pathlib import Path
from flint import nmod_mat
import gzip, json, sys, struct

DATA = Path(__file__).resolve().parent / "data"


def shape(s):
    return tuple(ord(c) - 64 for c in s)


def read(w, t):
    z = Path("r" + str(w), t).read_bytes()
    n, m = struct.unpack("ii", z[:8])
    return nmod_mat(n, m, list(memoryview(z)[8:].cast("b")), p)


def cols(A, pivots):
    m = A.nrows()
    return nmod_mat(m, len(pivots), [A[i, j] for i in range(m) for j in pivots], p)


def concatenate(n, parts):
    return nmod_mat(
        n,
        sum(X.ncols() for X in parts),
        [X[i, j] for i in range(n) for X in parts for j in range(X.ncols())],
        p,
    )


def simple():
    g = Counter()
    for s in "FCC FCCA FDC GCC FCCAA FDCA FDD GCCA GDC GDD".split():
        g[s, 10] += 1
    for (
        s
    ) in "EDCB FCCB FDCA GCCA GDC HCC FED FFC ICC GDD GDD GEC GEC HDC HDC HDC".split():
        g[s, 12] += 1
    return g


def check():
    A = {tuple(x["t"]): x for x in json.load(gzip.open(DATA / "sp3.json.gz"))}
    U = Counter({(t, y): n for t, q in A.items() for y, n in enumerate(q["stable"])})
    R = Counter(
        {
            (shape(s), int(y)): int(n)
            for s, y, _, n in map(str.split, open(DATA / "cartan.txt"))
        }
    )
    R[(), 0] = 1
    need = set()
    excess = Counter()
    for (t, y), n in U.items():
        if len(t) < 3 or n == R[t, y]:
            continue
        k = "".join(chr(i + 64) for i in t)
        excess[k, y] = A[t]["stable_image"][y] - R[t, y]
        for r in range(1, t[2] - 1):
            target = tuple(x - r for x in t[:3]) + (2,) * r + t[3:]
            if A[target]["H"][y - r]:
                need.add((k, y))
    assert len(need) == 36 and set(+excess) <= need and set(simple()) <= need
    gain = simple()
    print(
        "possible inputs",
        len(need),
        "leading excess",
        sum(excess.values()),
        "simple",
        sum(gain.values()),
    )
    done = {}
    for row in Path("l6").read_text().splitlines():
        s, y, _, _, k, *_ = row.split()
        name = s + "-" + y
        t, i, k = shape(s), int(y), int(k)
        assert U[t, i] == k, (name, k, U[t, i])
        if not k:
            continue
        A, D = read(6, name), read(3, name)
        pivots = [int(v) for v in Path("pick", name).read_text().split()]
        assert A.nrows() == k == len(pivots)
        assert D.nrows() == R[t, i]
        E = cols(D, pivots)
        K, n = E.nullspace()
        assert n == k - R[t, i]
        expected = n - excess[s, i] - gain[s, i]
        if (s, i) not in need:
            # Diagonal rank equals the stable image and no shifted target survives here.
            assert expected == n
            done[name] = cols(K, range(n))
            continue
        need.remove((s, i))
        offset = 0
        parts = []
        ordinary = None
        for line in Path("source", name).read_text().splitlines():
            a, b, h = line.split()
            Z = done[a + "-" + b]
            if h == "3" and ordinary is None:
                ordinary = concatenate(k, parts).rank()
            indices = range(offset, offset + Z.nrows())
            if Z.ncols():
                parts.append(cols(A, indices) * Z)
                assert not cols(D, indices) * Z
            offset += Z.nrows()
        assert offset == A.ncols() == D.ncols()
        L, r = concatenate(k, parts).transpose().rref()
        M = cols(A, pivots).solve(cols(L.transpose(), range(r)))
        assert not E * M
        print(
            name,
            "input",
            k,
            "diagonal kernel",
            n,
            "required",
            expected,
            "generated",
            r if ordinary is None else ordinary,
            "with quartic",
            r,
        )
        assert r == expected
        done[name] = M
    assert not need


if __name__ == "__main__":
    p = int(sys.argv[1])
    if not __debug__ or p not in (251, 239):
        raise ValueError
    check()
