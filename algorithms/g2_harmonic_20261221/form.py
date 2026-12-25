"""Compute the normal equations of the full classical boundary space."""

import hashlib
import time
import numpy as np
from blocks import S, apply, clear, key, nc, pack, parse, rowcol, witness
from field import dir1, Kernel, mul8
from gram import factors
from linear import indices
from ranks import random_columns

cols = {}
for w, x in [("2233", "233"), ("22223", "2223"), ("222222", "22222")]:
    _, j = rowcol(indices(key(S, w, x)))
    cols[w] = np.sort(j)
assert list(map(len, cols.values())) == [2183, 11558, 7690]
offsets = dict(zip(cols, (0, 2183, 13765)))
size = 21455
extra = random_columns(18396, 24, 191)


def signed(x):
    return np.asarray(x, dtype="b", order="C")


def wick(x, M):
    n, r = M.shape
    H = np.empty_like(M)
    at = 0
    for sl, A, B in factors(x):
        assert sl.start == at
        at = sl.stop
        p, q = len(A), len(B)
        V = mul8(A, M[sl].reshape(p, q * r)).reshape(p, q, r)
        for i in range(0, p, 16):
            Z = V[i : i + 16]
            k = len(Z)
            R = mul8(B, Z.transpose(1, 0, 2).reshape(q, k * r))
            H[sl].reshape(p, q, r)[i : i + k] = R.reshape(q, k, r).transpose(1, 0, 2)
    assert at == n
    return H


def contributions(x):
    if x == "233":
        return ("2233",), 0, 2183
    if x == "2223":
        return ("2233", "22223"), 0, 13765
    assert x == "22222"
    return ("22223", "222222"), 2183, size + 1


def matrices(x):
    n = nc(S, parse(x))
    packets, lo, hi = contributions(x)
    M = np.empty((n, hi - lo), dtype="b")
    at = 0
    for w in packets:
        assert offsets[w] == at + lo
        f = pack(S, w, x)
        print(x, w, "pack", f.stat().st_size, flush=True)
        K = Kernel(f)
        assert K.m == n
        m = len(cols[w])
        for j in range(0, n, 1024):
            M[j : j + 1024, at : at + m] = K.at(np.arange(j, min(n, j + 1024)), cols[w])
        del K
        at += m
        if w == "22223":
            M[:, at : at + 24] = apply(f, extra)
            at += 24
    if x == "22222":
        M[:, at:] = witness()["source"]
        at += 1
    assert at == hi - lo
    return M


def add(x, full):
    start = time.time()
    M = matrices(x)
    n, r = M.shape
    H = wick(x, M)
    print(x, "weighted", M.shape, round(time.time() - start, 2), flush=True)
    _, lo, hi = contributions(x)
    for i in range(0, r, 2048):
        j = min(i + 2048, r)
        dst = full[lo + i : lo + j, lo:hi]
        # Work in short inner slices to keep the working set bounded.
        C = np.array(dst, dtype="b", order="C", copy=True)
        for u in range(0, n, 4096):
            mul8(M[u : u + 4096, i:j].T, H[u : u + 4096], C)
        dst[:] = C
    print(x, "multiplied", round(time.time() - start, 2), flush=True)
    for i in range(0, r, 512):
        j = min(i + 512, r)
        assert np.array_equal(
            full[lo + i : lo + j, lo:hi], full[lo:hi, lo + i : lo + j].T
        )
    clear()


if __name__ == "__main__":
    full = np.memmap(
        dir1 / "normal.bin", mode="w+", dtype="b", shape=(size + 1, size + 1)
    )
    for x in ["233", "2223", "22222"]:
        add(x, full)
        full.flush()
    digest = hashlib.sha256(full).hexdigest()
    print("normal", full.shape, digest, int(full[-1, -1]))
    assert digest == "2a14fe8a2936180467c8c0faf0a136200293dfce651e19be0826192da6bca6b2"
