"""Check the two product tensors independently of the cochain elimination."""

from flint import nmod_mat as Mat
from hashlib import sha256
from itertools import chain
from pathlib import Path
import gzip, json

ROOT = Path(__file__).resolve().parents[1]


def cols(A, v):
    return Mat(
        A.nrows(), len(v), [A[i, j] for i in range(A.nrows()) for j in v], A.modulus()
    )


def one(A, j=0):
    return cols(A, [j])


def tail(A, h=1):
    return cols(A, range(h, A.ncols()))


def ker(A):
    v, n = A.nullspace()
    return cols(v, range(n))


def cat(*v):
    return Mat(
        v[0].nrows(),
        sum(x.ncols() for x in v),
        list(
            chain.from_iterable(
                row for q in zip(*(x.tolist() for x in v), strict=True) for row in q
            )
        ),
        v[0].modulus(),
    )


def stack(*v):
    return cat(*(x.transpose() for x in v)).transpose()


def span(A):
    x, n = A.transpose().rref()
    return cols(x.transpose(), range(n))


def residue(A, B):
    R, n = A.transpose().rref()
    pivot = [next(j for j in range(R.ncols()) if R[i, j]) for i in range(n)]
    v = cols(B.transpose(), pivot)
    return B - (v * cols(R.transpose(), range(n)).transpose()).transpose()


def solve(A, b):
    # Here the correction on closed identities has rank one.
    assert A.rank() == 1 and b.ncols() == 1
    i = next(i for i in range(A.nrows()) if any(A[i, j] for j in range(A.ncols())))
    j = next(j for j in range(A.ncols()) if A[i, j])
    z = Mat(A.ncols(), 1, A.modulus())
    z[j, 0] = b[i, 0] / A[i, j]
    assert A * z == b
    return z, i, j, int(z[j, 0])


def load(d, g, t, p):
    f = (
        ROOT
        / (
            {
                "B": "so7_window_20261221/level30/data/so7.json.gz",
                "C": "sp3_window_20261221/level30/data/sp3.json.gz",
            }[g]
        )
    )
    data = {"".join(chr(64 + i) for i in v["t"]): v for v in json.load(gzip.open(f))}
    v = {"FCCB": "EBBBB", "EDCB": "DCBBB"}[t]
    path = d / (g + t + str(p))
    out = {}
    passed = set()
    digest = sha256()
    for line in (path / "log").read_text().splitlines():
        w = line.split()
        if w[0] == "space":
            s, i, n = w[1:4]
            assert int(n) in {data[s][k][int(i)] for k in ("cover", "relations")}
        if w[0] == "file":
            name = w[1]
            m, n, r = map(int, w[2:])
            b = (path / name).read_bytes()
            assert len(b) == m * n
            digest.update(b)
            a = Mat(m, n, list(memoryview(b).cast("b")), p)
            assert a.rank() == r
            out[name] = a
        if w[:2] == ["primitive", "C"]:
            assert list(map(int, w[2:])) == ([1, 0] if g == "B" else [2, 1])
            passed.add("primitive")
        if w[0] == "source":
            assert int(w[2]) == data["DCCB"]["cover_out"][10]
            passed.add("source")
        if w[0] == "section":
            a = data[w[1]]
            assert list(map(int, w[2:])) == [
                a["ideal_out"][10],
                a["cover"][10] - a["cover_out"][9],
                a["relations"][10] - a["ideal_out"][9],
            ]
            assert not a["ideal_kernel"][10]
        if w[0] == "freedom":
            assert list(map(int, w[2:])) == [data[w[1]]["ideal_out"][9]] * 3
            passed.add(w[1])
        if w[:3] == ["route", "CBBB", "CBBBB"]:
            out["angle"] = int(w[-1])
        if w[0] == "split":
            a = data[v]
            assert list(map(int, w[1:])) == [
                a["relations"][12],
                a["relations"][11],
                a["relations"][12] - a["ideal_out"][11],
            ]
            passed.add("split")
        if w[0] == "kernel":
            assert int(w[1]) == data[t]["ideal_out"][12]
            passed.add("kernel")
    expected = {"split", "primitive", "kernel"}
    if g == "B":
        expected.update(("CBBBB", "DBBBA", "source"))
        expected.update(["EBBB"] if t == "FCCB" else ["CCBBA", "DCBB"])
        assert (path / "raw-labels").read_bytes() == (path / "labels").read_bytes()
    assert passed == expected
    out["labels"] = (path / "labels").read_bytes()
    digest.update(out["labels"])
    print(p, g, t, digest.hexdigest())
    return out


def pair(d, t, p):
    b, c = [load(d, g, t, p) for g in "BC"]
    assert b["labels"] == c["labels"]
    n = 55 if t == "EDCB" else 57
    B, C = tail(b["A"]), tail(c["A"])
    q, r = tail(b["Q"]), tail(c["Q"])
    assert B.rank() == C.rank() == n + 1
    K = span(B * ker(q))
    D = span(C * ker(r))
    assert K == D and K.ncols() == n
    assert cat(B, C).rank() == n + 2
    s, i, j, l = solve(q, one(b["Q"]) - b["L"])
    h, u, w, e = solve(r, -c["L"])
    y = one(b["X"]) - one(b["A"]) + B * s
    z = C * h
    assert r * h == -c["L"] and not one(c["A"]) and not one(c["Q"])
    assert b["L"].rank() == c["L"].rank() == 1
    assert tail(b["low"]).rank() == 13
    V = tail(b["X"])
    assert cat(K, V).rank() == n + 6
    assert cat(K, V, B, C).rank() == n + 8
    assert cat(K, V, y).rank() == cat(K, V, z).rank() == n + 7
    assert cat(B, V, y).rank() == n + 8 and cat(C, V, z).rank() == n + 7
    assert cat(K, V, y, z).rank() == n + 7
    print(
        p,
        t,
        "correction pivot and coefficient",
        i,
        j,
        l,
        u,
        w,
        e,
        "constant",
        n,
        "shift",
        6,
        "mixed increment",
        1,
    )
    return (
        b["low"],
        c["source"],
        span(residue(K, cat(y, z * b["angle"], V)).transpose()).transpose(),
    )


def check(d):
    for p in (251, 239):
        a, b, x = pair(d, "FCCB", p)
        f, g, y = pair(d, "EDCB", p)
        assert a == f and b == g
        M = stack(x, y)
        assert tail(M, 2).rank() == 6
        print(p, "simultaneous residue-field ranks", tail(M, 2).rank(), M.rank())
    print("eight product evaluations verified")
