"""The ordinary spin characters in arXiv:2101.00023 Table 24. Symbolic rotations."""

from collections import Counter
from itertools import product
from math import gcd
from sympy.polys.fields import field
from sympy import QQ
from marginal import system, dot


def multiply(left, right, cap):
    out = Counter()
    for u, c in left.items():
        for v, d in right.items():
            w = tuple(i + j for i, j in zip(u, v, strict=True))
            if all(x <= y for x, y in zip(w, cap, strict=True)):
                out[w] += c * d
    return out


def charged(g, r, cap, k, A, B):
    form, groups = system(g, r)
    roots = {a: max(groups) // length for length, seq in groups.items() for a in seq}
    res = Counter()
    zero = (0,) * r
    for alpha, n in roots.items():
        if k % n:
            continue
        factor = tuple(dot(u, alpha) for u in form)
        norm = dot(alpha, factor)
        for p in range(1, k // n + 1):
            q, rem = divmod(k // n, p)
            if rem:
                continue
            s, t = A**p, B**q
            coef = (t / s - s / t) / (t * s - 1 / (s * t))
            h = (s * t) ** 2
            for d in [1, -1]:
                v = {
                    tuple(i * u for u in alpha): coef * d * h ** (-i * d)
                    for i in range(int(d < 0), 1 + max(cap))
                }
                for b in roots:
                    if b == alpha:
                        continue
                    m, rem = divmod(d * 2 * dot(b, factor), norm)
                    assert rem == 0
                    if m:
                        z = s**m
                        u = {
                            tuple(i * x for x in b): z - 1 / z
                            for i in range(1, 1 + max(cap))
                        }
                        u[zero] = z
                        v = multiply(v, u, cap)
                res.update(v)
    res.pop(zero, None)
    return res


# Key: instanton degree, short and long electric degrees.
# Each block is for one nonnegative mass degree, starting at zero.
# The two digits of each spin label are twice the two spins.
table = {
    (1, 0, 1): ["2*01 10 12", "00 02 11", "01"],
    (1, 0, 2): ["2*03 12 14", "02 04 13", "03"],
    (1, 1, 1): ["4*01 3*10 12", "4*00 02 2*11", "2*01 10", "00"],
    (1, 1, 2): ["4*01 4*03 10 4*12 14", "00 5*02 04 2*11 2*13", "2*01 2*03 12", "02"],
    (1, 2, 1): ["4*01 3*10 12", "4*00 02 2*11", "2*01 10", "00"],
    (1, 2, 2): [
        "8*01 4*03 4*10 5*12 14",
        "5*00 6*02 04 4*11 2*13",
        "4*01 2*03 10 12",
        "00 02",
    ],
    (2, 0, 1): ["5*01 03 3*10 3*12 21 23", "4*00 2*02 3*11 13 22", "2*01 10 12", "00"],
    (2, 1, 1): [
        "12*01 03 10*10 6*12 4*21 23",
        "10*00 4*02 9*11 13 2*20 2*22",
        "5*01 4*10 2*12 21",
        "2*00 11",
    ],
}


def character(n, x):
    return sum(x**j for j in range(-n, n + 1, 2))


def trace(k, i, j, A, B):
    value = diff = 0
    for d, block in enumerate(table.get((k, i, j), [])):
        for term in block.split():
            count, _, spin = term.rpartition("*")
            a, b = map(int, spin)
            term = (
                int(count or 1)
                * (-1) ** (a + b)
                * character(a, A / B)
                * character(b, A * B)
            )
            assert (a + b + d) % 2 == 1
            value += term * ((A / B) ** d + int(d > 0) * (B / A) ** d)
            diff += term * d * ((A / B) ** d - (B / A) ** d)
    assert not value
    return diff / ((A - 1 / A) * (B - 1 / B))


def check():
    _, A, B = field("A,B", QQ)
    for k, top in [(1, 2), (2, 1)]:
        out = charged("G", 2, (top, top), k, A, B)
        for i, j in product(range(top + 1), repeat=2):
            if i + j == 0:
                continue
            z = 0
            for d in range(1, gcd(k, i, j) + 1):
                if k % d == i % d == j % d == 0:
                    z += trace(k // d, i // d, j // d, A**d, B**d)
            assert not out[i, j] - z, (k, i, j)
            print(
                "G2",
                k,
                i,
                j,
                "mass degrees",
                len(table.get((k, i, j), [])),
                "value zero, derivative matched",
                "terms",
                len(z.numer) if z else 0,
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
