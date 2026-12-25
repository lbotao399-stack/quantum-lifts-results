"""Independent paths, source cycle and FLINT target check at 251."""

from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import types
import numpy as np

from run import BASE, HERE, LIB, CXX, call
import subprocess

sys.path.insert(0, str(BASE))
from reference import common

common(30)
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

    def differential(t, y, pure=False):
        n, s = young.whole(t, y)
        m, r = young.whole(t, y + 1)
        if pure:
            n = s[(2, 2, 2)].stop - s[(2, 2, 2)].start
            m = r[(2, 2)].stop - r[(2, 2)].start
            s = {(2, 2, 2): slice(0, n)}
            r = {(2, 2): slice(0, m)}
        M = np.zeros((m, n), dtype=np.int16)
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

    import first_order as ordered

    src = (5, 3, 3, 1, 1)
    dst = (4, 2, 2, 2, 1, 1)
    work = Path(tmp)
    call(
        work,
        [
            CXX,
            "-O3",
            "-Wall",
            "-std=c++17",
            "-I",
            BASE,
            HERE / "cycle.cpp",
            BASE / "field.cpp",
            *LIB,
            "-o",
            "cycle",
        ],
    )
    split = differential(src, 10, True)
    m, n = split.shape
    print("Python pure-pair split", m, n, flush=True)
    raw = subprocess.check_output(
        [work / "cycle", str(m), str(n)],
        input=((split + 125) % 251 - 125).astype(np.int8).tobytes(),
    )
    x = np.frombuffer(raw, dtype=np.int8).astype("d")[:, None]
    assert x.shape == (9669, 1) and x.any()
    for start in range(0, m, 500):
        assert not ((split[start : start + 500].astype("d") @ x) % 251).any()
    del split
    assert not ordered.actd(src, 3, x).any()
    bare = ordered.ang(src, 3, x, dst)
    parts = ordered.mm(
        bare, ordered.centre(np.array([1, -4 * b.inv(3), -8 * b.inv(3)])[:, None])
    )
    assert parts.any() and not ordered.actd(dst, 2, parts).any()
    cols = differential(dst, 9)
    a, r = young.whole(dst, 10)
    image = np.zeros((a, 1), dtype=np.int16)
    image[r[(2, 2)]] = parts
    assert cols.shape == (2277, 4694)
    assert b.ranks(cols) == 1772
    assert b.ranks(np.hstack([cols, image])) == 1773
    print(
        "FLINT at 251, source",
        np.count_nonzero(x),
        "image",
        np.count_nonzero(image),
        "rank 1772 augmented 1773",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory(suffix=".nosync") as tmp:
        control(tmp)
