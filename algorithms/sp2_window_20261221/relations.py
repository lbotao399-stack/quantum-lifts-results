"""Common marked columns and all positive-order gains through level 31."""

from pathlib import Path

from flint import nmod_mat
import sys, struct

HERE = Path(__file__).resolve().parent

P, W = map(int, sys.argv[1:])


def read(w, t):
    z = Path("r" + str(w), t).read_bytes()
    n, m = struct.unpack("ii", z[:8])
    return nmod_mat(n, m, list(memoryview(z)[8:].cast("b")), P)


def cols(A, J):
    return nmod_mat(
        A.nrows(), len(J), [A[i, j] for i in range(A.nrows()) for j in J], P
    )


def concatenate(n, parts):
    return nmod_mat(
        n,
        sum(X.ncols() for X in parts),
        [X[i, j] for i in range(n) for X in parts for j in range(X.ncols())],
        P,
    )


from pages import data, shape, orders, free, spectrum


def ideal(d):
    spectrum.c.ad = lambda n, z: (spectrum.cover(z), 0)
    for s in ("DCC", "CBBB"):
        t = shape(s)
        v = d[t]
        out = []
        r = 0
        for y, ((u, _), n, h, a) in enumerate(
            zip(spectrum.c.cochains(0, t), v["C"], v["H"], v["stable"], strict=True)
        ):
            m = free(t, y) - a + (v["H"][y - 1] - v["stable"][y - 1] if y else 0)
            r = u - n - m - r
            assert min(r, m) >= 0
            out.append((u - n, m, r))
        assert not r
        print(s, "identity cochains, H, outgoing at 7, 8 and 9", out[7:10])
        assert out[7:10] == (
            [(56, 0, 48), (112, 6, 58), (67, 0, 9)]
            if s == "DCC"
            else [(34, 0, 20), (25, 2, 3), (3, 0, 0)]
        )


def check():
    d = data()
    H, S, T, B, U, R, G, outside, steps = orders(d)
    if W == 5:
        ideal(d)
    need = {(t, y) for t, y, *_ in steps if (y <= 10) == (W == 5)}
    if W == 5:
        need.update({("CCCAA", 8), ("CBBBB", 8), ("ECCBA", 10)})
    print("planes", W, "prime", P, "required inputs", len(need))
    done = {}
    for row in Path("l" + str(W)).read_text().splitlines():
        s, y, _, _, k, *_ = row.split()
        name = s + "-" + y
        t, i, k = shape(s), int(y), int(k)
        assert free(t, i) == k, (name, k, free(t, i))
        if not k:
            continue
        A, D = read(W, name), read(2, name)
        pivots = [int(v) for v in Path("pick", name).read_text().split()]
        assert A.nrows() == k == len(pivots)
        E = cols(D, pivots)
        K, n = E.nullspace()
        assert n == k - D.nrows()
        assert D.nrows() == R[t, i]
        b = B[t, i]
        if (s, i) not in need and (s, i) not in {(a, y) for a, y, *_ in steps}:
            assert b == R[t, i]
            done[name] = cols(K, range(n))
            continue
        need.discard((s, i))
        ordinary = None
        offset = 0
        parts = []
        for line in Path("source", name).read_text().splitlines():
            a, c, op = line.split()
            if op == "3":
                assert name in ("EDCA-10", "FDC-10", "EDD-10")
                if ordinary is None:
                    ordinary = concatenate(k, parts).rank()
            else:
                assert int(op) == 1 or int(op) % 2 == 0
            Z = done[a + "-" + c]
            indices = range(offset, offset + Z.nrows())
            if Z.ncols():
                parts.append(cols(A, indices) * Z)
                assert not cols(D, indices) * Z
            offset += Z.nrows()
        assert offset == A.ncols() == D.ncols()
        L, r = concatenate(k, parts).transpose().rref()
        M = cols(A, pivots).solve(cols(L.transpose(), range(r)))
        assert not E * M
        excess = k - b - G[t, i] - r
        print(
            name,
            "free",
            k,
            "diagonal",
            D.nrows(),
            "reduced",
            b,
            "simple",
            G[t, i],
            "ordinary",
            r if ordinary is None else ordinary,
            "generated",
            r,
            "unidentified",
            excess,
        )
        if name == "EDCA-10":
            assert ordinary == 93 and r == 94
        if name == "ECCBA-10":
            assert r == 186 and G[t, i] == 2 and b == 52
        assert excess == (2 if name == "DDDB-10" else 0)
        done[name] = M
    assert not need, need


if __name__ == "__main__":
    if not __debug__ or P not in (239, 251) or W not in (5, 6):
        raise ValueError()
    check()
