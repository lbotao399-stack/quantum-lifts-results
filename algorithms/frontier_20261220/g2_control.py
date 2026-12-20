"""Third rank calculation on both odd G2 multiplicities. No compiled path code."""

from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import types
import numpy as np

from reference import common

common(25)
import colour as b  # noqa: E402


def control(tmp):
    field = types.ModuleType("field")
    field.dir1 = Path(tmp)
    field.zeros = lambda *s: np.zeros(s, dtype="d")
    field.eye = lambda n: np.eye(n)
    field.con = lambda x: np.asarray(x, dtype="d")
    field.centre = lambda x: ((np.asarray(x, dtype="i") + 125) % 251 - 125).astype("d")
    field.invf = lambda X: field.centre(b.inverse(X))
    field.kernel = lambda X: field.centre(b.ker(X))

    def product(a, c):
        assert a.shape[1] < 10000
        return field.centre(a.astype("d") @ c)

    def pivots(X, all=False):
        q = b.pivs(X)
        r = b.pivs(X[q].T)
        return None, q, r

    field.mm = product
    field.rr = pivots
    sys.modules["field"] = field
    import young

    def differential(t, y):
        n, s = young.whole(t, y)
        m, r = young.whole(t, y + 1)
        M = np.zeros((m, n), "i")
        for w, f in s.items():
            for v in young.qlinks(w):
                if v not in r:
                    continue
                for x, z, k, A, B in young.packet(t, w, v):
                    cell = M[r[v], f][x, z]
                    cell[:] = (
                        cell + int(k) * np.kron(A.astype("i"), B.astype("i"))
                    ) % 251
        return M

    for t, row in [((5, 2, 2, 2), (472, 322, 149)), ((4, 3, 2, 2), (790, 549, 240))]:
        A = differential(t, 8)
        B = differential(t, 9)
        assert not ((B.astype("d") @ A) % 251).any()
        assert (A.shape[0], b.ranks(A), b.ranks(B)) == row
        print(
            "Python paths and FLINT",
            t,
            *row,
            "cohomology upper",
            row[0] - row[1] - row[2],
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory(dir=sys.argv[1], suffix=".nosync") as d:
        control(d)
