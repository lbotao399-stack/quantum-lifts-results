"""Proof of the two product kernels with the same conventions at both ranks."""

from conventions import ROOT, W
from cartan import (
    Counter,
    O,
    sg,
    sortpoly,
    tx,
    unmarked,
    Rows,
    ops,
    rows,
    iproj,
    cart,
    test,
    project,
    finite,
    prim,
    translated,
    idc,
)
from functools import cache
from flint import fmpz_mat
import json
import gzip
import csv
from ranks import ALG
from itertools import product


def square(a):
    keys = list(sorted(set().union(*a)))
    b = Rows()
    rk = []
    for t in keys:
        if b.add({i: h.get(t, 0) for i, h in enumerate(a) if t in h}):
            rk.append(t)
    return fmpz_mat([[h.get(t, 0) for h in a] for t in rk])


def sumrows(a, v):
    z = Counter()
    for h, n in zip(a, v):
        if n:
            for t, c in h.items():
                z[t] += int(n) * c
    return {t: c for t, c in z.items() if c}


def change_slot(v, i):
    a = 0
    for j, t in enumerate(v):
        for x, c in tx(t, i):
            n, y = sortpoly(v[:j] + (x,) + v[j + 1 :])
            if n:
                yield y, c * n * sg(a)
        a += sum(O[l] for l in t)


def trans(z, I):
    for i in I:
        h = Counter()
        for v, n in z.items():
            for w, g in change_slot(v, i):
                h[w] += g * n
        z = {w: r for w, r in h.items() if r}
    return z


@cache
def orbit(v):
    if not v:
        return {(): 1}
    x, *rest = v
    r = Counter()
    for y, n in orbit(tuple(rest)).items():
        r[tuple(sorted((x,) + y))] += n
    for j, y in enumerate(rest):
        z = tuple(sorted((*rest[:j], bytes(sorted(x + y)), *rest[j + 1 :])))
        for w, n in orbit(z).items():
            r[w] -= 2 * n
    return r


def mul(u, v):
    h = Counter()
    for s, a in u.items():
        for t, b in v.items():
            n, w = sortpoly(s + t)
            if n:
                h[w] += a * b * n
    return {w: r for w, r in h.items() if r}


def inputs(w):
    for i in range(2, 5):
        for j in range(2, 5):
            d = list(w)
            d[i] -= 1
            d[j] -= 1
            for v in unmarked(tuple(d)):
                if len(v) < 5:
                    continue
                if i < j:
                    yield (v, i, j), trans(orbit(v), [i, j])
                for n, x in enumerate(v):
                    if len(x) != 2:
                        continue
                    if len(v) == 6:
                        y = v[:n] + v[n + 1 :]
                        yield (
                            (y, i, x, j),
                            mul(trans(orbit(y), [i]), trans({(x,): 1}, [j])),
                        )
                        if i < j:
                            yield (y, i, j, x), mul(trans(orbit(y), [i, j]), {(x,): 1})
                            yield (y, x, i, j), mul(orbit(y), trans({(x,): 1}, [i, j]))


def sources(w, excess):
    if not excess:
        for v in unmarked(w):
            yield {v: 1}
    if excess == 1:
        yield from ops(w)
    if excess == 2:
        for _, _, z in rows(w):
            yield z


def scan(w, excess, target, rank=4):
    stable = Rows()
    diag = Rows()
    for row in sources(w, excess):
        if any(any(len(t) > 2 * rank for t in v) for v in row):
            continue
        z = project(row, w)
        if stable.add(z):
            diag.add(finite(z, rank))
        if len(stable.rows) == target[0]:
            break
    actual = len(stable.rows), len(diag.rows)
    print("Cartan lower bounds", w, actual, flush=True)
    assert actual == target
    return stable


def specified_product():
    code = {s: t for s, t in zip("XYZ", idc[2:])}

    def trace(word):
        return bytes(code[x] for x in word)

    terms = json.loads((ROOT / "product.json").read_text())
    h = Counter()
    for line in terms:
        a = {tuple(trace(t) for t in line["scalar"]): 1}
        for t, l in reversed(line["marked"]):
            A = translated(trace(t), tuple("+-XYZ".index(i) for i in l))
            a = mul({(v,): c for v, c in A}, a)
        assert all(len(t) <= 8 for v in a for t in v)
        z = iproj(a, W[0])
        for v, c in z.items():
            h[v] += c * line["coefficient"]
    s = {v: c for v, c in h.items() if c}
    assert len(terms) == 34 and len(s) == 1885
    assert not cart(s)
    x, a = test(s)
    assert x == [39, -1, 3] and a == 40 and 1728 * a == 72 * 960
    print("product", len(terms), len(s), x, "coefficient", -24 * a, flush=True)
    return s


def scalar_tests():
    # The pure first-jet scalar relations used in inputs().
    requested = set()
    w = W[0]
    for i, j in product(range(2, 5), repeat=2):
        q = list(w)
        q[i] -= 1
        q[j] -= 1
        for v in unmarked(tuple(q)):
            if len(v) < 5:
                continue
            requested.add(tuple(q))
            if len(v) == 6:
                for t in v:
                    r = list(q)
                    for c in t:
                        r[idc.index(c)] -= 1
                    requested.add(tuple(r))
    with gzip.open(ALG / "so9_window_20261221/data/so9.csv.gz", "rt") as f:
        data = {}
        for line in csv.DictReader(f):
            w = tuple(
                int(line[k])
                for k in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3")
            )
            if w in requested and int(line["length"]) == sum(w):
                data[w] = int(line["stable_image"])
    assert set(data) == requested
    for q, m in data.items():
        g = Rows()
        for v in unmarked(q):
            g.add(finite({v: 1}))
        assert len(g.rows) == m
    print("scalar weight checks", len(requested))


def common(s):
    h = Rows()
    for label, z in inputs(W[0]):
        a = iproj(z, W[0])
        if h.add(a):
            assert not cart(a) and not test(a)[1]
    assert len(h.rows) == 9
    w = (0, 0, 8, 3, 2)
    f = Rows()
    base = []
    for row in ops(w):
        u = iproj(row, w)
        if f.add(u):
            base.append(u)
    c = list(map(cart, base))
    m = square(c)
    N, n = m.nullspace()
    assert (len(base), m.nrows(), n) == (51, 42, 9)
    for r in N.transpose().tolist()[:n]:
        u = prim(sumrows(base, r))
        assert not cart(u)
        v = iproj(trans(u, [4]), W[0])
        if h.add(v):
            assert not test(v)[1] and not cart(v)
    assert len(h.rows) == 10 and h.add(s)
    print("common independent relations", 10, "with product", len(h.rows))


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    special = specified_product()
    scalar_tests()
    common(special)
    for w, r, v in zip(W, [2, 1, 2, 1], [(95, 84), (222, 178), (448, 441), (29, 26)]):
        scan(w, r, v)
