"""The SO(9) terminal coefficient projected on the three symmetric trace tests."""

from collections import Counter
from itertools import product, permutations
from functools import cache
from math import factorial, prod
from fractions import Fraction as Q
from flint import fmpq_mat


def add(u, v):
    return tuple(x + y for x, y in zip(u, v))


def sing(n, i, k=1):
    return tuple(k * int(i == j) for j in range(n))


def sign(p):
    return (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1 :])


def multi(x):
    return factorial(sum(x)) // prod(factorial(i) for i in x)


def trmul(u, v):
    return tuple(sorted(u + v, key=lambda x: (-sum(x), x)))


# binomials in three rows of a traceless 2 by 2 pencil
def times(u, v):
    h = Counter()
    for x, n in u.items():
        for y, m in v.items():
            h[add(x, y)] += n * m
    return h


zero = (0,) * 9
unit = {zero: 1}
pencil = {}
vol = Counter()
for p in permutations(range(3)):
    v = list(zero)
    for i, j in enumerate(p):
        v[3 * i + j] = 1
    vol[tuple(v)] = sign(p)
for i in range(3):
    for j in range(3):
        z = Counter()
        for a, b, k in [(0, 0, 2), (1, 2, 1), (2, 1, 1)]:
            z[add(sing(9, 3 * i + a), sing(9, 3 * j + b))] += k
        pencil[i, j] = z


@cache
def F(r):
    z = times(vol, vol)
    for _ in range(r):
        z = times(z, pencil[0, 0])
    return {k: n * prod(map(factorial, k)) for k, n in z.items() if n}


@cache
def rowpack(m):
    if not any(m):
        return unit
    z = Counter()
    for i, k in enumerate(m):
        if k:
            left = list(m)
            left[i] -= 1
            for j, l in enumerate(left):
                if l:
                    q = left[:]
                    q[j] -= 1
                    if sum(q) % 2:
                        raise ValueError()
                    t = times(rowpack(tuple(q)), pencil[i, j])
                    for key, n in t.items():
                        z[key] += n
    return z


def labels(m):
    return {
        v: rowpack(v) for v in product(*(range(x + 1) for x in m)) if not sum(v) % 2
    }


@cache
def expand(m):
    if not any(m):
        return {(): unit}
    z = {}
    for x, t in labels(m).items():
        if not any(x):
            continue
        c = Q(-1, sum(x))
        for h, poly in expand(tuple(i - j for i, j in zip(m, x))).items():
            y = trmul((x + (0,),), h)
            if y in z:
                continue
            b = prod(factorial(i) for i in Counter(y).values())
            g = prod(factorial(i) for i in Counter(h).values())
            z[y] = {key: a * c * g / b for key, a in times(t, poly).items() if a}
    return z


def build(r, mark):
    out = Counter()
    m = (2 + 2 * r, 2, 2)
    goal = F(r)
    for w, t in labels(m).items():
        if not mark and any(w):
            continue
        for h, poly in expand(tuple(i - j for i, j in zip(m, w))).items():
            if len(h) < 2:
                continue
            val = sum(goal.get(key, 0) * coef for key, coef in times(t, poly).items())
            if val:
                out[trmul(h, (w + (2,),))] = val * Q(2 if mark else 1, 2 ** (3 + r))
    return out


def quadratic(z):
    return {trmul(h, ((2, 0, 0, 0),)): c for h, c in z.items()}


@cache
def functionals(shape):
    n = len(shape)
    Z = (0,) * 4

    def det(S):
        z = {}
        for p in permutations(range(4)):
            v = [Z] * n
            for i, j in zip(S, p):
                v[i] = sing(4, j)
            z[tuple(v)] = sign(p)
        return z

    A = range(4)
    f = Counter()
    multiplicity = prod(factorial(k) for k in Counter(shape).values())
    for v, c in det(A).items():
        for w, d in det(A).items():
            h = tuple(map(add, v, w))
            m = tuple(add(t, sing(4, 0, shape[k] - sum(t))) for k, t in enumerate(h))
            repeats = prod(factorial(k) for k in Counter(m).values())
            f[trmul(m, ())] += (
                c * d * Q(repeats, multiplicity * prod(multi(t) for t in m))
            )
    return f


def verify():
    from labelled import second

    z = [build(2, False), build(2, True), quadratic(build(1, True))]
    T = []
    for shape in [(2,) * 6, (6, 2, 2, 2), (4, 4, 2, 2)]:
        f = functionals(shape)
        row = [sum(f.get(t, 0) * n for t, n in r.items()) for r in z]
        print("cycles", shape, *row)
        T.append(row)
    assert T == second()
    v = fmpq_mat([[str(x) for x in r] for r in T]).det()
    print("determinant", v)
    assert str(v) == "-27433728/5"
    return T


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("run with assertions")
    verify()
