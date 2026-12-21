"""Generate constant Laurent relations over each residue field."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE.parent), str(ROOT / "so9_sp4_marked_20261221/planes")]
from compare import diagram, shape, code
from products29 import orders
from flint import nmod_mat
import struct

p = int(sys.argv[1])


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


def check():
    U, R, B, C, O, P, out, steps = orders(
        diagram(HERE.parent, "so7"), diagram(HERE.parent, "sp3")
    )
    need = {(a, y) for a, y, *_ in steps}
    assert all((code(t), i) in need for t, i in (B - R))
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
        expected = k - B[t, i] - O[t, i]
        assert expected == k - C[t, i] - P[t, i]
        if (s, i) not in need:
            # Both leading kernels are diagonal and all final targets vanish.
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
    if not __debug__ or p not in (251, 239):
        raise ValueError
    check()
