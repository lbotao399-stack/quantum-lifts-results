"""Separate residue check of raw entries and a direct interval check of the physical pencil."""

import gzip
import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np
from flint import arb, arb_mat, fmpq, ctx

p = 1000033
keys = ["metric", "energy", "internal"]


def coefficient(x):
    a = Fraction(x)
    return a.numerator * pow(a.denominator, -1, p) % p


def loadcol(path):
    v = np.loadtxt(path, skiprows=1, dtype=str, ndmin=2)
    d = int(path.read_text().splitlines()[0].split()[-1])
    return (
        np.array([int(x) % p for x in v.flat], dtype=np.int64).reshape(v.shape)
        * pow(d, -1, p)
    ) % p


def sub(f, m, n):
    a = np.zeros(m * n, dtype=np.int64)
    z = f.readline().split()
    for i in range(0, len(z), 2):
        a[int(z[i])] = coefficient(z[i + 1])
    return a.reshape(m, n)


def matrices(where, raw):
    total = 0
    for y, a in raw.items():
        offsets = a["origins"]
        U = {k: loadcol(where / (k + ".kernel")) for k in offsets}
        for k, v in U.items():
            with (where / (k + ".system")).open() as f:
                r, n, i, j, h = map(int, f.readline().split())
                assert v.shape == (n, h)
                f.readline()
                f.readline()
                piv = list(map(int, f.readline().split()))
                assert np.array_equal(v[piv], np.eye(h))
                for x in range(r):
                    row = f.readline().split()
                    cols = list(map(int, row[::2]))
                    z = np.array([coefficient(q) for q in row[1::2]], dtype=np.int64)
                    assert not np.any((z @ v[cols]) % p)
        M = np.zeros((3, len(a["metric"]), len(a["metric"])), dtype=np.int64)
        with (where / ("pairs" + str(9 - int(y)))).open() as f:
            while line := f.readline():
                if line.startswith("T"):
                    _, l, r = line.split()
                    continue
                _, w, o, x, c, b, d, z = line.split()
                i, j, c, b, d = map(int, [o, x, c, b, d])
                C = sub(f, c, c)
                L = U[l][i : i + c * b]
                R = U[r][j : j + c * d]
                s = slice(offsets[l], offsets[l] + L.shape[1])
                t = slice(offsets[r], offsets[r] + R.shape[1])
                for k in range(3):
                    P = np.kron(C, sub(f, b, d)) % p
                    assert max(P.shape) < 2000
                    v = ((L.T @ P) % p @ R) % p * coefficient(z) % p
                    M[k, s, t] += v
                    if l != r:
                        M[k, t, s] += v.T
        for i, key in enumerate(keys):
            assert np.array_equal(
                M[i] % p, [[coefficient(x) for x in row] for row in a[key]]
            )
            total += M[i].size
    print(
        "full Kronecker products and both radial equations at",
        p,
        "verified",
        total,
        flush=True,
    )


def array(a):
    return arb_mat([[arb(fmpq(x)) for x in row] for row in a])


def norm(M):
    return max(sum(abs(x).abs_upper() for x in row).abs_upper() for row in M.tolist())


def pencil(where, raw):
    ctx.prec = 384
    out = json.loads((where / "spectrum.json").read_bytes())
    scale = 1 << out["bits"]
    domain = raw["7"]
    g = array(domain["metric"])
    n = g.nrows()
    I = arb_mat(n, n)
    B = arb_mat(n, n)
    C = arb_mat(n, n)
    for i in range(n):
        I[i, i] = B[i, i] = C[i, i] = 1
        if i and i % 2:
            B[i - 1, i] = 1
            C[i - 1, i] = -1
    assert B * C == I
    for key in ["energy", "internal"]:
        packet = gzip.decompress((where / (key + ".vectors.gz")).read_bytes())
        meta = out[key]
        assert sha256(packet).hexdigest() == meta["vectors_sha256"]
        V = arb_mat(json.loads(packet)) / scale
        P = array(domain[key])
        d = arb_mat(n, n)
        for i, z in enumerate(meta["centres"]):
            d[i, i] = arb(z) / scale
        for Y, A, M in [
            (V, P, g),
            (C * V, B.transpose() * P * B, B.transpose() * g * B),
        ]:
            # Direct residual before multiplying by Y^t, using the entire
            # rational input, also after a nonorthogonal physical basis change.
            r = Y.transpose() * (A * Y - M * Y * d)
            e = Y.transpose() * M * Y - I
            assert norm(e) < arb(2) ** -120
            radius = norm(r) / (1 - norm(e))
            assert radius < arb(2) ** -120
            assert all(
                arb(x - y) / scale > 2 * radius
                for x, y in zip(meta["centres"][1:], meta["centres"])
            )
        print(
            key, "two direct interval solves, absolute radius below 2^-120", flush=True
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    root = Path(sys.argv[1])
    raw = json.loads(gzip.decompress((root / "forms.json.gz").read_bytes()))
    matrices(Path(sys.argv[2]) if len(sys.argv) > 2 else root, raw)
    pencil(root, raw)
