"""Exact checks for LOCUS.md and VACUA.md. The all-colour proofs are in the notes."""

from fractions import Fraction
from math import comb, factorial
from random import Random

from flint import fmpq, fmpq_mat

from cayley import letter
from leigh import split
from support import fundamental
from traces18 import integral, rank
from words22 import clear, words


def identity(n):
    u = fmpq_mat(n, n)
    for i in range(n):
        u[i, i] = 1
    return u


def block(a, i, j, m, n):
    return fmpq_mat(
        [[a[k, other] for other in range(j, j + n)] for k in range(i, i + m)]
    )


def place(a, i, j, u):
    for k in range(u.nrows()):
        for other in range(u.ncols()):
            a[i + k, j + other] = u[k, other]


def trace(a):
    return sum(a[i, i] for i in range(a.nrows()))


def bracket(a, b):
    return a * b - b * a


def stabilizer(*fields):
    """Dimension of the common traceless centralizer, by rational linear equations."""
    n = fields[0].nrows()
    m = fmpq_mat(n * n * len(fields) + 1, n * n)
    for i in range(n):
        m[0, i * n + i] = 1
        for j in range(n):
            for h, a in enumerate(fields):
                t = 1 + h * n * n + i * n + j
                for k in range(n):
                    m[t, k * n + j] += a[i, k]
                    m[t, i * n + k] -= a[k, j]
    return n * n - m.rank()


def bridge(n):
    j = fmpq_mat(n, n)
    for i in range(n // 2):
        k, other = 2 * i + 1, (2 * i + 2) % n
        j[k, other] = j[other, k] = 1
    assert j * j == identity(n) and not trace(j)
    return j


def flat(*fields):
    n = fields[0].nrows()
    d = fmpq_mat(n, n)
    for x in fields:
        assert not trace(x) and x * x == identity(n) * (trace(x * x) / n)
        d += bracket(x, x.transpose())
    assert d == fmpq_mat(n, n)


def vacua(n):
    q = n // 2
    j = bridge(n)
    x, y, z = (fmpq_mat(n, n) for _ in range(3))
    for k in range(q):
        u = fmpq(k + 1, q + 1)
        c, s = (1 - u * u) / (1 + u * u), 2 * u / (1 + u * u)
        place(y, 2 * k, 2 * k, fmpq_mat([[1, 0], [0, -1]]))
        place(z, 2 * k, 2 * k, fmpq_mat([[c, s], [s, -c]]))
    flat(x, y, z)
    assert trace(y * z) > 0
    assert stabilizer(y, z) == q - 1 and stabilizer(j, y, z) == 0
    if n < 6:
        return
    x[0, 1] = 1
    place(y, 0, 0, fmpq_mat([[0, 5], [13, 0]]) * fmpq(1, 12))
    for k in range(1, q):
        place(y, 2 * k, 2 * k, fmpq_mat([[1, 8], [8, -1]]) * fmpq(1, 12))
    s = identity(n)
    s[0, 0] = s[2, 2] = fmpq(5, 13)
    s[0, 2] = -fmpq(12, 13)
    s[2, 0] = -s[0, 2]
    assert s.transpose() * s == identity(n)
    z = s.transpose() * j * s
    flat(x, y, z)
    assert stabilizer(x, y, z) == 0
    assert x.rank() == 1 and x * x == fmpq_mat(n, n)
    assert trace(x * y) == fmpq(13, 12) and trace(x * z) == fmpq(12, 13)
    assert trace(x * y * x * z) == trace(x * y) * trace(x * z) == 1
    assert trace(y * y) == fmpq(65 * n, 144)
    if n == 6:
        assert 2 * trace(y * y) * trace(x * y) == fmpq(845, 144)


def chart(n, r):
    """Exact substitution tests off the critical locus, with nonzero transverse variables."""
    m = n - 2 * r
    rng = Random(100 * n + r)

    def mat(k, other):
        return fmpq_mat(k, other, [rng.randrange(-6, 7) for _ in range(k * other)])

    x = mat(n, n)
    place(x, 0, r, identity(r))
    x[n - 1, n - 1] -= trace(x)
    t = identity(n)
    place(t, 0, 0, block(x, 0, r, n, r))
    u = t.inv() * x * t
    s = identity(n)
    if m:
        place(s, r, 2 * r, -block(u, 0, 2 * r, r, m))
    u = s.inv() * u * s
    assert block(u, 0, r, n, r) == block(identity(n), 0, 0, n, r)
    b = block(u, 0, 0, r, r)
    c = block(u, r, 0, r, r)
    a = trace(u * u) / n
    f = u * u - identity(n) * a
    assert block(f, 0, r, r, r) == b and block(f, r, r, r, r) == c - identity(r) * a
    if not m:
        assert not trace(b)
        return
    h = block(u, 2 * r, 2 * r, m, m)
    assert block(u, 0, 2 * r, r, m) == fmpq_mat(r, m)
    assert block(f, 0, 2 * r, r, m) == block(u, r, 2 * r, r, m)
    assert block(f, 2 * r, r, m, r) == block(u, 2 * r, 0, m, r)
    assert a * m == trace(b * b) + trace(h * h) + 2 * trace(c - identity(r) * a)
    h += identity(m) * (trace(b) / m)
    assert not trace(h)
    a = trace(h * h) / m
    v = fmpq_mat(n, n)
    place(v, 0, r, identity(r))
    place(v, r, 0, identity(r) * a)
    place(v, 2 * r, 2 * r, h)
    d = v * v - identity(n) * a
    assert not trace(d)
    assert block(d, 2 * r, 2 * r, m, m) == h * h - identity(m) * a
    # Polarize the two odd slots by two independent integer matrices.
    p, other = mat(n, n), mat(n, n)
    for g in (p, other):
        g[0, 0] -= trace(g)

    def residue(i, j):
        o = block(i, 2 * r, 2 * r, m, m)
        w = block(j, 2 * r, 2 * r, m, m)
        outside = (
            block(i, 2 * r, 0, m, 2 * r)
            * block(v, 0, 0, 2 * r, 2 * r)
            * block(j, 0, 2 * r, 2 * r, m)
        )
        return trace(d * i * v * j) - trace(
            (h * h - identity(m) * a)
            * (
                (o - identity(m) * (trace(o) / m))
                * h
                * (w - identity(m) * (trace(w) / m))
                + outside
            )
        )

    assert residue(p, other) == residue(other, p)


def variation(col, n):
    """First variation of formal scalar traces at an involution with V=J/N."""
    value = 0
    for w, x in col.items():
        ordinary, delta = 1, 0
        for t in w:
            assert all(i in (0, 1) for i, _, _ in t)
            external = any(i == 1 for i, _, _ in t)
            k = len(t) - int(external)
            f = k % 2 if external else n * (1 - k % 2)
            v = (
                k // 2
                if external and not k % 2
                else n * (k // 2)
                if not external and k % 2
                else 0
            )
            ordinary, delta = ordinary * f, ordinary * v + delta * f
        value += x * delta
    return value


def open_test(n):
    q = n // 2

    def slots(x, a):
        return tuple(sorted(map(letter, "X" * x + "A" * a + "Y")))

    inputs = list(words(slots(n - 2, 1)))
    rows = []
    for w in inputs:
        col = split(w, n, None, 1)
        value = 1
        for t in w:
            value *= (
                (len(t) - 1) % 2
                if any(i == 1 for i, _, _ in t)
                else n * (1 - len(t) % 2)
            )
        assert variation(col, n) == value
        rows.append(integral(col))
    boundary = rank([integral(split(v, n, None, 1)) for v in words(slots(n - 4, 2))])
    h = fundamental(n, "Y")
    d = Fraction(variation(h, n), factorial(n))
    assert d == coefficient(q)
    universal = rank(rows)
    assert len(inputs) - universal - boundary == 1
    assert rank(rows + [h]) == universal
    print(
        "N",
        n,
        "one-dual domain,split,boundaries",
        len(inputs),
        universal,
        boundary,
        "characteristic variation",
        d,
    )
    clear()


def coefficient(q):
    x = (
        -2
        * q
        * sum(
            (-1) ** (q - 1 - i) * comb(q - 1, i) * Fraction(i, 2 * i + 1)
            for i in range(1, q)
        )
    )
    y = Fraction((-1) ** (q - 1) * q)
    for i in range(1, q):
        y *= Fraction(2 * i, 2 * i + 1)
    assert x == y and x
    return x


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    for n in range(4, 15, 2):
        for r in range(1, n // 2 + 1):
            chart(n, r)
        vacua(n)
        open_test(n)
    for q in range(2, 65):
        coefficient(q)
    assert Fraction(-88, 8 * 7) - 3 == Fraction(-32, 7)
    print(
        "Verified chart substitutions and vacua through N=14, characteristic variation through N=128."
    )


if __name__ == "__main__":
    main()
