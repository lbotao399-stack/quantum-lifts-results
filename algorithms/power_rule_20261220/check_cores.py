"""Cross-check the direct core calculation using the unmarked Hessian and pure cuts."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, prod
from cores import trace, add, cut, row, specialize


def signs(p):
    return (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])


def differences():
    # Check every position, including swaps across the chosen sorting order.
    n = 0
    for length in range(7):
        for word in product(range(3), repeat=length):
            for mask in range(4):
                x = trace(word, mask)
                assert x == trace(word[1:] + word[:1], mask)
                assert x == add(
                    {}, trace(word[::-1], mask), (-1) ** (length + mask.bit_count())
                )
                for i in range(length - 1):
                    a, b = word[i : i + 2]
                    if a == b:
                        continue
                    alt = word[:i] + (b, a) + word[i + 2 :]
                    t = word[i + 2 :] + word[:i]
                    value = trace(alt, mask).copy()
                    for j, k in enumerate(t):
                        if a + b + k == 3 and k not in (a, b):
                            add(
                                value,
                                cut(mask, t[:j], t[j + 1 :]),
                                -2 * signs([a, b, k]),
                            )
                    assert value == x
                    n += 1
    print("adjacent exchanges", n)


def projected(r, c):
    # Actual determinant differential, six exterior markers in native order.
    bare = tuple((g, (), i) for g in (1, 2) for i in (1, 2, 3))
    totals = {}
    for perm in product(permutations(range(3)), repeat=r):
        plus = tuple(sorted((0, (k,), i + 1) for p in perm for i, k in enumerate(p)))
        add(totals, row(c, r, (3, bare + plus, ())), prod(map(signs, perm)))
    return totals


def evaluate(c, r, poly, d):
    p = c + d + 2
    N = 2 * c + d + 4
    m = p - r - 3
    D = factorial(r) * factorial(r + 1) * factorial(r + 2) // 2
    # Undo row multiplier and apply m!/(2^m D_r) as in the independent tests.
    q = F(8 * factorial(m), factorial(p - r) * D)
    data = Counter()
    for traces, x in specialize(poly, d).items():
        if all(g in (0, 3) and len(t) == 2 and t[0] == t[1] for g, t in traces):
            data[len(traces), sum(g == 3 for g, t in traces)] += x * q
    first = 16 - 2 * N + 3 * m
    if r == 1:
        assert data[(0, 0)] == F(first, 4) and len(data) == 1
    else:
        second = 92 - 10 * N + F(31 * m, 2)
        assert data[0, 0] == (second + F(first**2, 2)) / 4
        assert data[3, 0] == F(1, 384)
        assert data[3, 1] == -F(m + 5, 64)
    return data


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    differences()
    for c in range(1, 5):
        r = (c + 1) // 2
        poly = projected(r, c)
        assert max(i for tr, i in poly) <= 4 * r + 3
        # More values than the polynomial degree bound.
        start = max(1, 5 - 2 * c)
        for d in range(start, start + 4 * r + 4):
            v = evaluate(c, r, poly, d)
        print("c", c, "polynomial comparison points", 4 * r + 4, "last", dict(v))
    print("CORE SIGNS, NATIVE FACTORS AND UNMARKED COLUMNS PASSED")


if __name__ == "__main__":
    main()
