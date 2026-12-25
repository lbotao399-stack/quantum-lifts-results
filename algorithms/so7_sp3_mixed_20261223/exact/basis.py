"""Recover the quotient coordinates from the symmetric prefix projections."""

from pathlib import Path
import json
from itertools import chain
from flint import fmpq_mat as Mat, fmpq as Q, nmod_mat

from factors import factor
from minor import load, write


def take(A, indices):
    return Mat(
        A.nrows(), len(indices), [A[i, j] for i in range(A.nrows()) for j in indices]
    )


def pick(A, indices):
    return take(A.transpose(), indices).transpose()


def cat(*v):
    return Mat(
        v[0].nrows(),
        sum(q.ncols() for q in v),
        list(
            chain.from_iterable(
                row for z in zip(*(v1.tolist() for v1 in v), strict=True) for row in z
            )
        ),
    )


def stack(*v):
    return cat(*(x.transpose() for x in v)).transpose()


def piv(A, p=251):
    B = nmod_mat(
        A.nrows(),
        A.ncols(),
        [int(x.p) % p * pow(int(x.q), -1, p) % p for x in A.entries()],
        p,
    )
    R, n = B.rref()
    return [next(j for j in range(R.ncols()) if R[i, j]) for i in range(n)]


def solve(A, b):
    v = piv(A)
    u = piv(take(A, v).transpose())
    B = pick(take(A, v), u)
    x = B.solve(pick(b, u), algorithm="dixon")
    ans = Mat(A.ncols(), b.ncols())
    for i, k in enumerate(v):
        for j in range(x.ncols()):
            ans[k, j] = x[i, j]
    assert A * ans == b
    return ans


def ker(A):
    n = A.ncols()
    v = piv(A)
    rest = [j for j in range(n) if j not in v]
    Y = Mat(n, len(rest))
    if not rest:
        return Y
    for j, x in enumerate(rest):
        Y[x, j] = 1
    Y -= solve(A, take(A, rest))
    assert not A * Y
    return Y


def span(A):
    v = piv(A)
    z = take(A, v)
    assert z * solve(z, A) == A
    return z


def find(tag):
    return [int(x) for x in Path("pick", tag).read_text().split()]


def mapto(tag):
    Z = load("r6/" + tag + ".phi")
    for i, (s, n, v, x) in enumerate(
        map(str.split, Path("r6/" + tag + ".meta").read_text().splitlines())
    ):
        a = factor(s, int(n)) * int(x)
        b = Q(a.numerator, a.denominator)
        for j in range(Z.ncols()):
            Z[i, j] *= b
    return Z


def unpack(a, t):
    idx = []
    for i, l in enumerate(Path(t + ".in").read_text().splitlines()):
        v = l.split("/")[-1].split()
        if (
            l.startswith("BB ")
            and len(v) < 4
            and (
                len(v) == 1
                or sum(ord(x) - 64 for x in v[1]) - sum(ord(x) - 64 for x in v[0]) == 4
            )
        ):
            idx.append(i)

    assert a.nrows() == i + 1
    return pick(a, idx)


def lower(t):
    v = find(t)
    Z = ker(take(load("r3/" + t), v))
    if t == "FCC-10":
        a = load("r6/" + t)
        b = []
        o = 0
        for r in Path("source", t).read_text().splitlines():
            u, i, n = r.split()
            q = u + "-" + i
            J = lower(q)
            b.append(take(a, range(o, o + J.nrows())) * J)
            o += J.nrows()
        Z = take(a, v).solve(span(cat(*b)))
        assert Z.ncols() == 9 and not take(load("r3/" + t), v) * Z
    return Z


def charts(tag):
    t = tag + "-12"
    H = mapto(tag)
    A = load("r6/" + tag + ".all")
    C = load("r3/" + t)
    N = 55 if tag == "EDCB" else 57
    B = load("r6/" + t)
    piv0 = find(t)
    assert len(piv0) == B.nrows() == N + 2 + C.nrows()
    assert take(A, piv0) * take(B, piv0).solve(B) == A
    k = 0
    K = []
    for rec in Path("source", t).read_text().splitlines():
        s, y, h = rec.split()
        a = s + "-" + y
        Z = lower(a)
        out = take(A, range(k, k + Z.nrows()))
        if a == "DCCB-10":
            V = out
        K.append(out * Z)
        assert not take(C, range(k, k + Z.nrows())) * Z
        k += Z.nrows()
    assert k == A.ncols()
    K = span(cat(*K))
    D = ker(take(C, piv0))
    R = take(A, piv0) * D
    assert K.ncols() == N and R.ncols() == N + 2
    assert V.ncols() == 13 and len(piv(cat(R, V))) == N + 8
    print(tag, "before cutting", K.ncols(), R.ncols(), V.ncols())
    K, V, R = H * K, H * V, H * R
    T = cat(K, V, R)
    L = piv(T)
    assert L[55:61] == [N + j for j in [0, 1, 2, 4, 5, 8]]
    chosen = [j - N - 13 for j in L[-2:]]
    assert chosen == ([7, 8] if tag == "EDCB" else [10, 11])
    write(tag + ".last", take(D, chosen))
    U = span(K)
    Y = span(cat(K, V))
    Z = span(cat(K, V, R))
    assert (U.ncols(), Y.ncols(), Z.ncols()) == (55, 61, 63)
    print(tag, "after cutting", U.ncols(), Y.ncols(), Z.ncols())
    x = unpack(load("../B/low-X"), "DCCB")
    g = mapto("DCCB")
    u = solve(g, x)
    m = H * load("r6/" + tag + ".cup")
    assert not m * ker(g) and len(piv(g)) == len(piv(m)) == 38
    X = (m * u) * Q(1, 264)
    print(tag, "source", len(piv(g)), len(piv(m)), X.nrows(), X.ncols())
    write(tag + ".x", X)
    write(tag + ".k", U)
    write(tag + ".v", V)
    write(tag + ".chart", Z)
    write(tag + ".r", R)


def records():
    # Each pivot references exactly one earlier pivot, or a scalar power.
    out = {}
    for name in sorted(x.name for x in Path("pick").iterdir()):
        p = find(name)
        if not p:
            continue
        s, y = name.split("-")
        recipes = []
        for v in Path("source", name).read_text().splitlines():
            t, i, n = v.split()
            if int(n) == 3:
                # The quartic derivations test relations after all pivot recipes.
                assert len(recipes) > max(p)
                break
            if t == "-":
                recipes.append(["power", int(n)])
                continue
            t = t + "-" + i
            for j in range(len(find(t))):
                degree = sum(ord(q) - 64 for q in s) - sum(
                    ord(q) - 64 for q in t.split("-")[0]
                )
                assert int(n) == degree and int(y) - int(i) == (
                    0 if degree == 1 else degree
                )
                recipes.append([t, j, "translate" if degree == 1 else int(n)])
        if len(s) == 1 and int(y) == ord(s) - 64 and len(recipes) <= max(p):
            recipes.append(["power", int(y)])
        out[name] = [recipes[j] for j in p]
    names = set(["DCCB-10", "EDCB-12", "FCCB-12"])
    while True:
        extra = set(r[0] for k in names for r in out[k] if r[0] != "power") - names
        if not extra:
            break
        names.update(extra)
    sub = {k: out[k] for k in out if k in names}
    Path("recipes.json").write_text(json.dumps(sub, separators=(",", ":")) + "\n")
    return sub


if __name__ == "__main__":
    for tag in ("EDCB", "FCCB"):
        charts(tag)
    records()
