"""Check all three rational certificates in the orthogonal resolution."""

from fractions import Fraction as F
import os
import gzip
from tempfile import TemporaryDirectory
from pathlib import Path
from section import HERE, inspect, code, cut, section0, combine
import action
import contraction
import deletion
import endpoints
import local
import traces
import symbols


def read():
    def factor(f):
        return (
            f[0],
            (-1 if f[1] == "s" else int(f[1])),
            tuple(int(i) - 1 for i in f[2:]),
        )

    v = []
    with gzip.open(HERE / "vectors.txt.gz", "rt", encoding="ascii") as f:
        for key in ("X", "T", "V"):
            a, d, n = f.readline().split()
            d = int(d)
            assert a == key and d > 0
            y = {}
            for i in range(int(n)):
                c, *s = f.readline().split()
                w = tuple(map(factor, s))
                assert w not in y and int(c)
                y[w] = int(c)
            v.append((y, d))
        assert not f.read()
    return v


def chart():
    cwd = Path.cwd()
    with TemporaryDirectory() as tmp:
        try:
            os.chdir(tmp)
            symbols.chart.construct()
            symbols.chart.check()
            return symbols.get()
        finally:
            os.chdir(cwd)


def verify(P):
    if not __debug__:
        raise RuntimeError("enable assertions")
    deletion.trace(P)
    contraction.telescoping()
    local.check()
    endpoints.check()
    (X, m), (W, a), (V, d) = read()
    assert m == 1 and a == 2 and d == 9538427289600
    print("input", len(X), "hook", len(W), "boundary", len(V), flush=True)
    source = code("EDBBB")
    t = code("FECB")
    low = code("FCCB")
    inspect(X, source, 11, 1)
    assert all(h != "L" for w in X for h, i, u in w)
    assert not cut(X, source, 12)
    inspect(W, t, 10, 0, True)
    assert not traces.proj(W)
    inspect(V, t, 11, 1)
    assert not deletion.transfer(t, W)
    A = deletion.transfer(t, V)
    inspect(A, low, 11, 1)
    assert not cut(A, low, 12)
    assert not any(("B" == h and i == -1 and len(u) == 3) for w in A for h, i, u in w)
    print("lower projection", len(A), "scalar three-slot terms", 0, flush=True)
    z, h = traces.stable(P)
    print("stable open", len(z), "one hook", len(h))
    assert not deletion.transfer(t, h)
    assert not combine([cut(W, t, 11), section0(h, t, 11)], [1, -a])
    R = traces.trans(W)
    H = section0(combine([z, R], [1, F(-1, a)]), t, 12)
    inspect(H, t, 12, 2)
    assert not cut(H, t, 13)
    print("corrected trace", len(H), flush=True)
    q = action.first(X)
    Q = section0(q, t, 12)
    inspect(Q, t, 12, 2)
    assert not cut(Q, t, 13)
    print("first action", len(q), "projected", len(Q), flush=True)
    ratio = F(21242325, 22)
    C = cut(V, t, 12)
    assert not combine([H, Q, C], [1, -ratio, F(-1, d)])
    print("cut", len(C), "residual", 0)
    print("trace scale", F(16, 9) * ratio, "annihilator", 609, 940)


if __name__ == "__main__":
    verify(chart())
