"""Independent columns in the common space of liftable leading relations."""

from pathlib import Path

import csv
import struct
import json
import gzip
import sys
from flint import nmod_mat

HOME = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(HOME / "so9_sp4_marked_20261221/ideal"))
from identities import name  # noqa: E402

p = int(sys.argv[1]) if len(sys.argv) > 1 else 251
s = HOME / "sp4_33_20261221" / "data"
pdir = HOME / "so9_sp4_33_20261221" / "data"
upper = {
    name(tuple(v["t"])): v["stable"] for v in json.load(gzip.open(s / "sp4.json.gz"))
}
planes = {
    a + "-" + b: int(d)
    for a, b, c, d in (q.split() for q in (s / "cartan.txt").read_text().splitlines())
}
rows = {
    v["shape"] + "-" + v["Y"]: v
    for v in csv.DictReader((pdir / "comparison.csv").open())
}
shifts = {
    v["input"] + "-" + v["Y"]
    for v in csv.DictReader((pdir / "marked-shifts.csv").open())
}


def mat(n, m):
    return nmod_mat(n, m, p)


def read(w, t):
    z = Path("r" + str(w), t).read_bytes()
    n, m = struct.unpack("ii", z[:8])
    return nmod_mat(n, m, list(memoryview(z)[8:].cast("b")), p)


def cols(A, pivots):
    m = A.nrows()
    return nmod_mat(m, len(pivots), [A[i, j] for i in range(m) for j in pivots], p)


def basis(A):
    u, r = A.transpose().rref()
    return cols(u.transpose(), range(r))


def cat(n, v):
    if not v:
        return mat(n, 0)
    return nmod_mat(
        n,
        sum(q.ncols() for q in v),
        [e for i in range(n) for q in v for e in [q[i, j] for j in range(q.ncols())]],
        p,
    )


def build():
    done = {}
    for line in Path("l7").read_text().splitlines():
        a, b, x, y, z, *_ = line.split()
        t = a + "-" + b
        k = int(z)
        if a in upper:
            assert upper[a][int(b)] == k, (t, upper[a][int(b)], k)
        if not k:
            continue
        A = read(7, t)
        C = read(4, t)
        assert A.nrows() == k
        pivots = [int(v) for v in Path("pick", t).read_text().split()]
        assert len(pivots) == k
        if a in upper:
            assert planes.get(t, 0) == C.nrows(), (t, C.nrows(), planes.get(t))
        if k == C.nrows():
            done[t] = mat(k, 0)
            continue
        E = cols(C, pivots)
        M, n = E.nullspace()
        assert n == k - C.nrows()
        K = cols(M, range(n))
        if t in rows:
            V = rows[t]
            q = k - max(int(V["SO9_leading"]), int(V["Sp4_leading"]))
            assert int(V["stable"]) == k and int(V["plane_lower"]) == C.nrows()
        else:
            q = n
        if t not in shifts and n == q and a in upper:
            done[t] = K
            continue
        assert a in upper
        offset = 0
        parts = []
        ranks = []
        previous = "1"
        for u in Path("source", t).read_text().splitlines():
            c, d, h = u.split()
            R = done[c + "-" + d]
            m = R.nrows()
            if h in ("3", "-1") and previous != h:
                ranks.append(cat(k, parts).rank())
            previous = h
            if R.ncols():
                parts.append(cols(A, range(offset, offset + m)) * R)
                assert not cols(C, range(offset, offset + m)) * R
            offset += m
        assert offset + (len(a) == 1 and int(b) == ord(a) - 64) == A.ncols()
        U = basis(cat(k, parts))
        D = cols(A, pivots).solve(U) if U.ncols() else mat(k, 0)
        assert not E * D
        ranks.append(D.ncols())
        print(
            t, "input", k, "diagonal kernel", n, "common at most", q, "generated", ranks
        )
        assert D.ncols() <= q
        done[t] = D
    return done


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    result = build()
    for t, expected in zip(
        "DCCBB-12 EEEA-14 FEE-14 GFC-14 GECA-14 FFCA-14".split(),
        [7, 17, 29, 90, 191, 83],
        strict=True,
    ):
        assert result[t].ncols() == expected
