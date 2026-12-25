"""Jet tests in the free central projection of the higher-rank examples."""

from collections import Counter
from math import factorial
from fractions import Fraction
from itertools import product
from flint import fmpz_mat


def add(*terms):
    out = Counter()
    for scalar, x in terms:
        for w, v in x.items():
            out[w] += scalar * v
    return {w: n for w, n in out.items() if n}


def mul(*args):
    a = {(): 1}
    for b in args:
        out = Counter()
        for u, c in a.items():
            for v, d in b.items():
                out[tuple(sorted(u + v))] += c * d
        a = {w: n for w, n in out.items() if n}
    return a


def undotted(flavour, k):
    return {((flavour, 0, 0),) * k: 1}


def deriv(f, operation):
    out = Counter()
    for w, c in f.items():
        for pos, slot in enumerate(w):
            n, extra = operation(*slot)
            if n:
                key = tuple(sorted(w[:pos] + extra + w[pos + 1 :]))
                out[key] += c * n
    return {w: v for w, v in out.items() if v}


def T(f, i, j):
    for _ in range(i):
        f = deriv(f, lambda a, p, q: (1, ((a, p + 1, q),)))
    for _ in range(j):
        f = deriv(f, lambda a, p, q: (1, ((a, p, q + 1),)))
    return f


def invariant(f):
    return all(
        not deriv(f, op)
        for op in (
            lambda a, p, q: (q, ((a, p + 1, q - 1),)),
            lambda a, p, q: (p, ((a, p - 1, q + 1),)),
        )
    )


def euler(f):
    orders = {(p, q) for w in f for a, p, q in w if a == 1}
    result = {}
    for i, j in orders:
        g = deriv(f, lambda a, p, q: (int((a, p, q) == (1, i, j)), ()))
        result = add((1, result), ((-1) ** (i + j), T(g, i, j)))
    return result


def rank(cols):
    rows = sorted(set().union(*(set(x) for x in cols)))
    return fmpz_mat([[x.get(row, 0) for x in cols] for row in rows]).rank()


def quotient(k):
    # All distinct monomials with one dot in each possible predecessor weight.
    base = next(iter(mul(undotted(1, k), undotted(2, 2), undotted(3, 2))))
    cols = []
    for i, j in ((1, 0), (0, 1)):
        for a in (1, 2, 3):
            w = list(base)
            w[w.index((a, 0, 0))] = (a, i, j)
            cols.append(T({tuple(sorted(w)): 1}, j, i))
    assert all(not euler(c) for c in cols)
    p, s = undotted(2, 2), undotted(3, 2)
    singlet = add((1, mul(T(p, 1, 0), T(s, 0, 1))), (-1, mul(T(p, 0, 1), T(s, 1, 0))))
    assert invariant(singlet)
    assert singlet == add(
        (1, T(mul(p, T(s, 0, 1)), 1, 0)), (-1, T(mul(p, T(s, 1, 0)), 0, 1))
    )
    image = mul(undotted(1, k), singlet)
    assert euler(image) == add((k, mul(undotted(1, k - 1), singlet)))
    a = rank(cols)
    b = rank(cols + [image])
    assert (a, b) == (5, 6)
    print(
        "k, translation columns, rank before and with the dotted singlet:",
        k,
        len(cols),
        a,
        b,
    )


def two_singlets(k):
    def hessian(a):
        p = undotted(a, 2)
        return [T(p, 2 - i, i) for i in range(3)]

    p, q, r = hessian(2)
    x, y, z = hessian(3)
    u = mul(add((1, mul(p, r)), (-1, mul(q, q))), add((1, mul(x, z)), (-1, mul(y, y))))
    pair = add((1, mul(p, z)), (-2, mul(q, y)), (1, mul(r, x)))
    v = mul(pair, pair)
    assert invariant(u) and invariant(v)
    vals = []
    for w in (u, v):
        f = mul(undotted(1, k), w)
        assert not euler(T(f, 1, 0)) and not euler(T(f, 0, 1))
        vals.append(euler(f))
    assert rank(vals) == 2
    print("k, Hessian singlet supports and Euler rank:", k, len(u), len(v), rank(vals))


def adjunction():
    def norm(p, q, h):
        return Fraction(factorial(h - 1), factorial(p) * factorial(q))

    n = 0
    for size, p, q in product(range(4), range(9), range(9)):
        h = size + p + q
        if not h:
            continue
        assert (p + 1) * norm(p + 1, q, h + 1) == h * norm(p, q, h)
        assert (q + 1) * norm(p, q + 1, h + 1) == h * norm(p, q, h)
        n += 2
    print("Divided-jet adjunction identities:", n)


def run():
    adjunction()
    for k in (11, 15, 20, 36):
        quotient(k)
        two_singlets(k)


if __name__ == "__main__":
    run()
