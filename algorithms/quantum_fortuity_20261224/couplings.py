"""Exact checks of the universal product relation and its exceptional fibres."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from math import comb
from pathlib import Path

from leigh import (
    space,
    trace_relations,
    split,
    matrix,
    h,
    q,
    normal,
    deg,
    derivative,
    multiply,
    livetwo,
)
from triangle import one, anti

HERE = Path(__file__).resolve().parent
W = ((7, 0, 0, 0), (4, 0, 1, 1), (1, 0, 2, 2))
Y = (5, 4, 3)
SRC = [space(w, y) for w, y in zip(W, Y, strict=True)]
OUT = [space(w, y + 1) for w, y in zip(W, Y, strict=True)]
REL = [trace_relations(w, y + 1, 3) for w, y in zip(W, Y, strict=True)]
SOURCES = sum(SRC, ())
ROWS = sum(OUT, ())
INDEX = {v: i for i, v in enumerate(ROWS)}


def add(u, c, v):
    for k, x in v.items():
        y = u.get(k, 0) + c * x
        if y:
            u[k] = y
        else:
            u.pop(k, None)
    return u


def targets():
    (s,) = livetwo((0, 0, 1, 1))
    (gp,) = livetwo((1, 0, 1, 0))
    (gm,) = livetwo((1, 0, 0, 1))
    a = multiply(s, add(derivative(gm, 1), -1, derivative(gp, 2)))
    b = add(multiply(derivative(s, 1), gm), -1, multiply(derivative(s, 2), gp))
    p = add(add({}, 3, a), -1, b)
    t = add(dict(a), 1, b)
    assert t == add(derivative(multiply(s, gm), 1), -1, derivative(multiply(s, gp), 2))
    for col in (p, t):
        assert not any(one(v, 3) for v in col)
        z = {}
        for v, r in col.items():
            add(z, r, split(v, 3))
        assert not z
    return p, t


P, T = targets()


def lower(col):
    a = Counter()
    for v, x in col.items():
        for i, t in enumerate(v):
            for j, (k, p, m) in enumerate(t):
                if not p:
                    continue
                w = t[:j] + ((k, p - 1, m),) + t[j + 1 :]
                u, s = normal(v[:i] + (w,) + v[i + 1 :])
                if s:
                    a[u] += s * x * (deg[k] + p + m - 1)
    return {u: x for u, x in a.items() if x}


def pencil():
    # No triangle can have two matter-potential vertices. Both matrices are affine.
    out = []
    for u in SOURCES:
        col = []
        for r, s in [(0, 0), (1, 0), (0, 1)]:
            col.append(split(u, 3, r, s) | one(u, 3, r, s))
        x, y, z = col
        add(y, -1, x)
        add(z, -1, x)
        assert add(add(dict(x), q, y), h, z) == (split(u, 3) | one(u, 3))
        out.append((x, y, z))
    return out


def coeff(entry):
    den = entry["denominator"]
    for i, a, b, m in entry["coefficients"]:
        assert a >= 0 and b >= 0 and m and den > 0
        yield i, a, b, Fraction(m, den)


def chain(entry, cols, ray):
    res = defaultdict(dict)
    for i, a, b, x in coeff(entry):
        assert 0 <= i < len(SOURCES)
        for j, c in enumerate(cols[i]):
            add(res[0 if ray else a + (j == 1), b + (j == 2)], x, c)
    if ray:
        add(res[0, 3], -1, P)
    else:
        # Subtract (1+q)^2 h^2 ((1-q)^3+h^3)^2 P.
        for k in range(3):
            for i in range(3):
                for j in range(3 * k + 1):
                    add(
                        res[i + j, 2 + 3 * (2 - k)],
                        -comb(2, k) * comb(2, i) * comb(3 * k, j) * (-1) ** j,
                        P,
                    )
    occupied = set(ROWS)
    assert all(set(v) <= occupied for v in res.values())
    for y, target, rel, rank in zip(Y, OUT, REL, [327, 201, 1], strict=True):
        keep = set(target)
        extra = [{k: x for k, x in v.items() if k in keep} for v in res.values()]
        assert matrix(target, rel).rank() == matrix(target, rel + extra).rank() == rank
    print(
        "Polynomial preimage",
        "q=1" if ray else "plane",
        len(entry["coefficients"]),
        "coefficients, residual trace ranks 327 201 1",
    )


def substitute(col, kind):
    c, x, y = col
    if kind.startswith("beta"):
        return c, x, y
    if kind.startswith("plus"):
        return add(dict(c), -1, x), x, y
    if kind.startswith("triangle"):
        return add(dict(c), -1, y), add(dict(x), 1, y), {}
    if kind == "origin":
        return add(dict(c), 1, x), {}, y
    return col


def dual(entry, kind, cols, values):
    vec = defaultdict(list)
    for i, a, b, x in coeff(entry):
        assert 0 <= i < len(ROWS)
        vec[ROWS[i]].append((a, b, x))

    def read(col):
        z = Counter()
        for j, v in enumerate(substitute(col, kind)):
            for w, x in v.items():
                for a, b, r in vec.get(w, ()):
                    z[a + (j == 1), b + (j == 2)] += r * x

        def keep(a, b):
            if kind.startswith("beta"):
                return b < (2 if kind == "betaP" else 1)
            if kind.startswith("plus"):
                return a < (2 if kind == "plusP" else 1)
            if kind == "origin":
                return b < 3
            return True

        return {k: x for k, x in z.items() if x and keep(*k)}

    start = int(kind == "first")
    for col in cols[start * len(SRC[0]) :]:
        assert not read(col), kind
    for rel in sum(REL[start:], []):
        assert not read((rel, {}, {})), kind
    result = [read((v, {}, {})) for v in [P, T]]
    assert result == values, (kind, result, values)
    print("Functional", kind, "validated", len(entry["coefficients"]), "coefficients")


def special(x, y, expected):
    a = [[split(v, 3, x, y) for v in row] for row in SRC]
    b = [[one(v, 3, x, y) for v in row] for row in SRC]
    full = [
        [r | s for r, s in zip(u, v, strict=True)] for u, v in zip(a, b, strict=True)
    ]
    diag = [matrix(t, r + c).rank() for t, r, c in zip(OUT, REL, a, strict=True)]

    def block(i, j):
        rows = sum(OUT[i:j], ())
        cols = sum(REL[i:j], []) + sum(full[i : j - 1], []) + a[j - 1]
        r = matrix(rows, cols).rank()
        return r, [matrix(rows, cols + [p]).rank() - r for p in (P, T)] if (i, j) == (
            1,
            3,
        ) else []

    left, _ = block(0, 2)
    right, hits = block(1, 3)
    total, _ = block(0, 3)
    result = (*diag, left, right, total, *hits)
    print(
        "At",
        x,
        y,
        "ranks",
        *result,
        "second",
        total - left - right + diag[1],
        flush=True,
    )
    assert result == expected


def main():
    assert len(SOURCES) == 864 and len(INDEX) == len(ROWS) == 1339
    assert not lower(P)
    assert lower(T) == {
        next(iter(multiply(livetwo((0, 0, 1, 1))[0], livetwo((1, 0, 0, 1))[0]))): 4
    }
    assert matrix(OUT[2], REL[2] + [split(v, 3) for v in SRC[2]] + [P, T]).rank() == 15
    for v in SRC[0]:
        assert sum(sorted((deg[k] for t in v for k, p, m in t), reverse=True)[:3]) <= 5
    for u in SOURCES:
        assert not anti(u, 3)
        v = u[-1]
        w = u[:-1] + (v[1:] + v[:1],)
        k, s = normal(w)
        assert k == u and one(w, 3) == {j: x * s for j, x in one(u, 3).items()}
    print(
        "Active triples, cyclic signs and anticommutators verified on",
        len(SOURCES),
        "words. Lowering 0 4",
    )
    data = json.loads(gzip.decompress((HERE / "couplings.json.gz").read_bytes()))
    cols = pencil()
    chain(data["plane"], cols, False)
    chain(data["ray"], cols, True)
    checks = {
        "first": [{(0, 0): 1, (1, 0): 1}, {}],
        "total1": [{}, {(0, 0): 1, (3, 0): -1, (0, 3): 1}],
        "total2": [{}, {(1, 1): 1}],
        "betaP": [{(a, 0): v for a, v in enumerate([1, 2, 3, 2, 1])}, {}],
        "betaT": [{}, {(0, 0): 1, (1, 0): 1, (2, 0): 1}],
        "plusP": [{(0, 3): 1, (0, 0): -1, (1, 0): Fraction(3, 2)}, {}],
        "plusT": [{}, {(0, 0): 1}],
        "triangleP": [{(1, 0): 1}, {}],
        "triangleT": [{}, {(1, 0): 1}],
        "origin": [{(0, 0): 1}, {}],
    }
    assert set(data) == set(checks) | {"plane", "ray"}
    for k, v in checks.items():
        dual(data[k], k, cols, v)
    special(q, h, (512, 498, 13, 1013, 511, 1027, 1, 1))
    special(0, -1, (508, 488, 13, 999, 503, 1015, 1, 0))
    special(-1, 1, (508, 495, 13, 1005, 509, 1019, 0, 1))


if __name__ == "__main__":
    main()
