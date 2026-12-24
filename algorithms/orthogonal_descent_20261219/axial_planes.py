"""Projection on separate planes in the distinguished H direction."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import factorial as fact

import sympy as sp

# odd variables  a,b,deformation, eta xi, L1 M1 L2 M2
odd = set("abefLMlm")


def merge(*ms):
    m = sum(ms, ())
    z = [i for i in m if i in odd]
    if len(z) != len(set(z)):
        return (), 0
    return tuple(sorted(m)), (-1) ** sum(
        x > y for i, x in enumerate(z) for y in z[i + 1 :]
    )


def plus(*args):
    d = Counter()
    for a in args:
        d.update(a)
    return {k: v for k, v in d.items() if v}


def scale(a, v):
    return {k: q * v for k, q in a.items() if q * v}


def mul(*args):
    a = {(): 1}
    for b in args:
        c = Counter()
        for x, m in a.items():
            for y, n in b.items():
                k, u = merge(x, y)
                if u:
                    c[k] += m * n * u
        a = {k: v for k, v in c.items() if v}
    return a


def mono(w, c=1):
    x, f = merge(tuple(w))
    return {x: f * c} if f else {}


def powr(a, k):
    return mul(*([a] * k))


def take(w, q):
    cc = Counter(w)
    if any(cc[k] < v for k, v in Counter(q).items()):
        return None, 0
    rem = tuple(sorted((cc - Counter(q)).elements()))
    return rem, merge(tuple(q), rem)[1]


A = plus(mono("X"), mono("eL"), mono("fM"))
B = plus(mono("x"), mono("el"), mono("fm"))
# f=a+sum c_i f_i at H
dev = {
    "w": (1, "LM"),
    "s": (3, ""),
    "a": (2, "L"),
    "b": (2, "M"),
    "d": (3, "LM"),
}


def deformation(name):
    n, g = dev[name]
    return mul(mono(name), powr(A, n), mono(g))


def slope(name):
    n, g = dev[name]
    return mul(
        mono(name),
        plus(*(mul(powr(A, i), powr(B, n - 1 - i)) for i in range(n))),
        mono(g),
    )


def plane(w, a, b):
    k = w.count(a)
    lab = "".join(v for v in b if v in w)
    if not k + len(lab):
        return "_"
    if (k + len(lab)) % 2:
        return None
    if k + len(lab) == 2:
        if k == 0:
            return ""
        if k == 1:
            return None
        return "+"
    return "Y" + str(k) + lab.upper()


def planes(f, n):
    d = Counter()
    for w, c in f.items():
        u, sign = take(w, [v for v in w if v not in "XxLMlm"])
        i = plane(u, "X", "LM")
        j = plane(u, "x", "lm") if n == 2 else ""
        if i is None or j is None:
            continue
        other = tuple(v for v in w if v not in "XxLMlm")
        key = other + tuple(k for k in (i, j) if k)
        d[key] += sign * c
    return dict(d)


# high odd Y labels require extending odd set in subsequent products
odd.update(["Y" + str(i) + k for i in range(3, 10, 2) for k in "LM"])


@cache
def raw(sel, r, p, N=None):
    # r to s=r-r%2 via ordered plane values
    h = Counter(sel)
    z = p - 3 - r - sum(len(dev[q][1]) for q in sel) // 2
    ds = plus(*(deformation(i) for i in h))
    W = mul(ds, plus(scale(A, 2), ds))
    P = planes(scale(W, -1), 1)
    P = {k: v for k, v in P.items() if all(k.count(i) <= h[i] for i in h)}
    U = C = mono("")
    for j in range(1, len(sel) + 1):
        U = scale(mul(U, P), F(1, j))
        U = {k: v for k, v in U.items() if all(k.count(i) <= h[i] for i in h)}
        C = plus(C, U)
    C = mul(C, plus(mono(""), mono("ef", 2)))
    if r % 2:
        slope1 = plus(mono(""), *(slope(i) for i in h))
        root = mul(
            plus(mono("L"), mono("l", -1)),
            plus(mono("M"), mono("m", -1)),
            plus(mono(""), mono("tLM", 2)),
            slope1,
        )
        Q = planes(scale(root, -4), 2)
        C = mul(C, Q)
    s = r // 2 * 2
    result = Counter()
    for w, x in C.items():
        rest, sign = take(w, sel + "ef")
        if not sign or any(k in sel for k in rest):
            continue
        m = z - rest.count("t")
        if m < 0:
            continue
        K = tuple(k for k in rest if k.startswith("Y"))
        tau = sum(int(k[1]) for k in K) // 2 + rest.count("+")
        if tau > s // 2:
            continue
        # number of occupied planes, total letters 2p+s, each higher Y
        # consumes length n+g, hence removes (n+g)/2-1 planes
        count = p + s // 2 - sum((int(k[1]) + len(k) - 2) // 2 - 1 for k in K)
        val = (
            sign
            * x
            * F(4**m, fact(m))
            * F((-1) ** tau * fact(s // 2), 2 * fact(s // 2 - tau))
        )
        if "_" in rest:
            val *= F(p + 12 if N is None else N, 2) - count
        result[K] += val
    return {k: v for k, v in result.items() if v}


def independent_columns():
    # Harmonic polarizations at residual grade six, see NINTH.md.
    from poles import singlet, types

    counts = {}
    for e in range(5):
        for t in types(e, 4):
            b = sum(g for n, g in t) // 2
            if b == 4:
                continue
            counts[str(t)] = sum(d for shape, d in singlet(t).items() if shape[0] <= 6)
    return counts


def combinations(p):
    # Isolate the two axial rows at grade seven with total eight scalar indices.
    cols = [(6, k) for k in ("", "w", "s", "ww")] + [
        (7, k) for k in ("", "w", "s", "d", "ww", "ws", "wd", "ab", "www", "wws", "wab")
    ]
    v = [raw(l, r, p) for r, l in cols]
    keys = sorted(set().union(*(a.keys() for a in v)))
    M = sp.Matrix([[a.get(k, 0) for a in v] for k in keys])
    assert M.shape == (9, 15) and M.rank() == 9
    out = [{(5, ""): 1}]
    for x in M.nullspace():
        if x[cols.index((7, "s"))]:
            continue
        out.append({c: F(a) for c, a in zip(cols, x) if a})
    names = ("", "w", "ww", "wws", "wab")
    assert [[row.get((7, k), 0) for k in names] for row in out[1:]] == sp.eye(
        5
    ).tolist()
    for name, b in [("G", 0), ("ZZ", 2)]:
        out.append({(7, name): 1, (6, name): -F((p - 10 - b + 4) * (p - 9 - b), 2)})
    if p == 14:
        exceptional = {(8, "wwd"): F(13, 4), (8, "wwws"): -F(9, 4), (8, "wwab"): 1}
        check = Counter()
        for (r, name), a in exceptional.items():
            check.update(scale(raw(name, r, p), a))
        assert not any(check.values())
        out.append(
            {
                (6, "ww"): -F(117, 16),
                (7, "wd"): F(13, 16),
                (7, "www"): -F(21, 2),
                (7, "wws"): -F(9, 16),
                (7, "wab"): F(1, 4),
                **exceptional,
            }
        )
    return out
