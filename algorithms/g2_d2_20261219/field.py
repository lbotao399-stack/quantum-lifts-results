"""Exact centred arithmetic modulo 251 and indexed Kronecker matrices."""

import os
from ctypes import CDLL, c_char_p, c_int, c_void_p
from pathlib import Path

import numpy as np

from colour import P, inverse

ROOT = Path(__file__).resolve().parent
dir1 = Path(os.environ["G2_WORK"]).resolve()
mod = CDLL(str(dir1 / "field.so"))
mod.product.argtypes = [c_int] * 3 + [c_void_p] * 3
mod.product.restype = None
mod.rref.argtypes = [c_int] * 3 + [c_void_p] * 3 + [c_int]
mod.rref.restype = c_int


def centre(A):
    a = np.asarray(A, dtype=np.int32, order="C")
    return ((a + P // 2) % P - P // 2).astype("f")


def zeros(*a):
    return np.zeros(a, dtype=np.float32)


def eye(a):
    return np.eye(a, dtype=np.float32)


def con(m):
    return np.ascontiguousarray(m, dtype="f")


def mm(x, y):
    n, k = x.shape
    l, m = y.shape
    assert k == l
    a, b = con(x), con(y)
    c = zeros(n, m)
    mod.product(n, k, m, a.ctypes.data, b.ctypes.data, c.ctypes.data)
    return c


def rr(X, stop=None, all=True, free=False):
    A = con(X)
    if not free and np.shares_memory(A, X):
        A = A.copy()
    m, n = A.shape
    b, c = np.zeros(m, np.int32), np.zeros(n, np.int32)
    r = mod.rref(
        m,
        n,
        n if stop is None else stop,
        A.ctypes.data,
        b.ctypes.data,
        c.ctypes.data,
        int(all),
    )
    return A[:r], b[:r], c[:r]


def kernel(A, free=False):
    n = A.shape[1]
    T, _, piv = rr(A, free=free)
    h = np.ones(n, bool)
    h[piv] = False
    W = zeros(n, n - len(piv))
    W[np.where(h)[0], np.arange(n - len(piv))] = 1
    W[piv] = -T[:, h]
    return W


def invf(A):
    n = len(A)
    if n == 0:
        return zeros(0, 0)
    if n < 35:
        return centre(inverse(A))
    W, _, piv = rr(np.hstack((A, eye(n))), n, free=True)
    assert len(piv) == n
    return con(W[:, n:])


def rank(A):
    return len(rr(A, all=False)[1])


def leftf(A):
    n = A.shape[1]
    _, b, c = rr(A, all=False)
    assert len(c) == n
    r = zeros(n, len(A))
    r[:, b] = invf(A[b])
    return r


assert P == 251
lib = mod


def decl(name, T, types):
    f = getattr(lib, name)
    f.argtypes = types
    f.restype = T
    return f


prod8 = decl("update", None, [c_int] * 3 + [c_void_p] * 3 + [c_int] * 2)
loadd = decl("load", c_void_p, [c_char_p])
dropd = decl("clean", None, [c_void_p])
make = decl("matrix", None, [c_void_p, c_int, c_int] + [c_void_p] * 3)


def mul8(a, b, c=None, sign=1):
    m, k = a.shape
    p, n = b.shape
    assert k == p
    if c is None:
        c = np.empty((m, n), np.int8)
        zero = 0
    else:
        zero = 1
    a = np.ascontiguousarray(a, dtype=np.int8)
    b = np.ascontiguousarray(b, dtype=np.int8)
    assert c.shape == (m, n) and c.flags.c_contiguous and c.dtype == np.int8
    if m * k * n:
        prod8(m, k, n, a.ctypes.data, b.ctypes.data, c.ctypes.data, sign, zero)
    elif not zero:
        c.fill(0)
    return c


class Kernel:
    def __init__(self, path):
        self.m, self.n = map(int, np.fromfile(path, np.int32, count=2))
        self.u = loadd(os.fsencode(path))

    def __del__(self):
        if hasattr(self, "u"):
            dropd(self.u)

    def at(self, u, v):
        u = np.ascontiguousarray(u, np.int32)
        v = np.ascontiguousarray(v, np.int32)
        assert np.all(u[:-1] < u[1:]) and np.all(v[:-1] < v[1:])
        C = np.zeros((len(u), len(v)), np.int8)
        make(self.u, len(u), len(v), u.ctypes.data, v.ctypes.data, C.ctypes.data)
        return C
