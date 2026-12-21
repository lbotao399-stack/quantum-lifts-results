"""Construct a functional using a separate modular elimination, then test it over Z."""

from pathlib import Path
from hashlib import sha256
import gzip
import json
import struct
import sys
import flint
import numpy as np

HERE = Path(__file__).resolve().parent


def read(p, label, m, n):
    raw = Path(label).read_bytes()
    print(p, label, m, n, sha256(raw).hexdigest(), flush=True)
    assert struct.unpack("=ii", raw[:8]) == (m, n)
    A = np.frombuffer(raw[8:], dtype=np.int8).reshape((m, n))
    assert abs(A).max() <= p // 2
    return A


def check(p):
    def matrix(A):
        return flint.nmod_mat(*A.shape, (A.astype(np.int32) % p).ravel().tolist(), p)

    X = read(p, "parent", 4238, 15)
    E = read(p, "E", 15, 9)
    K = read(p, "K", 37060, 9)
    Z = read(p, "P", 27710, 15)
    Q = read(p, "image", 1481, 9)
    C = read(p, "marked", 1481, 60)
    T = read(p, "T", 1481, 428)
    B = read(p, "boundary", 1481, 2030)
    A = read(p, "outgoing", 658, 1481)
    assert matrix(X).rank() == 15 and matrix(E).rank() == 9
    assert matrix(B).rank() == 958 and matrix(A).rank() == 522
    assert (matrix(A) * matrix(B)).rank() == 0
    U = np.hstack((B, T, C))
    M = matrix(U.T)
    if p == 239:
        # Reverse the pivot priority for both equations and unknowns.
        M = matrix(U[::-1, ::-1].T)
    W, h = M.nullspace()
    assert h == 1481 - 1192 and (M * W).rank() == 0
    D = np.array(W.tolist(), dtype=np.int64)[:, :h]
    if p == 239:
        D = D[::-1]
    V = D.T @ Q % p
    assert matrix(V).rank() == 1 and np.all(np.any(V, axis=0))
    index = int(np.flatnonzero(V[:, 0])[0])
    d = D[:, index].copy()
    d[d > p // 2] -= p
    assert not (d @ U % p).any()
    v = d @ Q % p
    assert np.all(v)
    print(p, "left nullity", h, "column", index, "residues", v.tolist(), flush=True)
    return dict(
        prime=p,
        coefficients=E[:, 0].tolist(),
        product=(Z.astype(np.int64) @ E[:, 0] % p).tolist(),
        primitive=K[:, 0].tolist(),
        image=Q[:, 0].tolist(),
        functional=d.tolist(),
        values=v.tolist(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    obj = check(int(sys.argv[1]))
    raw = (json.dumps(obj, separators=(",", ":")) + "\n").encode()
    f = HERE / ("witness-%s.json.gz" % sys.argv[1])
    if sys.argv[2:] == ["--record"]:
        f.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(f.read_bytes())
    print(f.name, "uncompressed", sha256(raw).hexdigest(), flush=True)
