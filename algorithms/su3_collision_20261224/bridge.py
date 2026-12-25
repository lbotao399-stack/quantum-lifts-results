"""Compare the ordered kernels before specializing any colour class."""

from fractions import Fraction as Q
from math import prod
from itertools import product


def bits(x):
    return tuple(i for i in range(3) if x >> i & 1)


def sign(word):
    return (-1) ** sum(j > i for v, i in enumerate(word) for j in word[:v])


def sigma(x):
    # coefficient of theta^{x^c} in delta x / delta C
    return (-1) ** x.bit_count() * sign(
        tuple(i + 3 if x >> i & 1 else i for i in range(3))
    )


def coord(lst):
    n = len(lst) - 1
    slots = [(k, i) for k, j in enumerate(lst) for i in bits(j)]
    left = (-1) ** (
        len(slots)
        + sum(
            (1 + x.bit_count()) * y.bit_count()
            for k, x in enumerate(lst)
            for y in lst[k + 1 :]
        )
    )
    res = {}
    for steps in product(range(2), repeat=3 * n):
        chosen = [(j // 3 + d, j % 3) for j, d in enumerate(steps)]
        if len(set(chosen)) < 3 * n or not set(chosen) <= set(slots):
            continue
        rest = sorted(set(slots) - set(chosen))
        if any(k not in (0, n) for k, i in rest):
            continue
        p, q = (sum(1 << i for k, i in rest if k == end) for end in (0, n))
        res[p, q] = (
            left
            * (-1) ** (sum(steps) + (1 + p.bit_count()) * q.bit_count())
            * sign(chosen + rest)
        )
    return res


def extract(lst):
    miss = tuple(i for x in lst for i in bits(7 ^ x))
    if len(set(miss)) != len(miss):
        return {}
    mask = 7 - sum(1 << i for i in miss)
    res = {}
    for p in range(8):
        if p & ~mask:
            continue
        q = mask ^ p
        res[p, q] = (
            prod(sigma(x) for x in lst)
            * sign(bits(p) + bits(q) + miss)
            * (-1)
            ** (
                len(miss) * (p.bit_count() + q.bit_count())
                + (1 + p.bit_count()) * q.bit_count()
            )
        )
    return res


def odd_slots():
    # Compare the incidence differences with the complementary derivatives.
    for n in (1, 2):
        terms = 0
        for inputs in product(range(8), repeat=n + 1):
            native = coord(inputs)
            assert native == extract(inputs)
            terms += len(native)
        assert terms == (64, 125)[n - 1]
        print("fan", n, "odd assignments, nonzero terms", 8 ** (n + 1), terms)


def colours():
    # Use the 3x3 matrix units, including the central direction which drops out of brackets.
    # Trace duality reverses the two labels. The published metric adds -1/2.
    from collections import Counter

    basis = list(product(range(3), repeat=2))

    def ad(x, y):
        (i, j), (k, h) = x, y
        out = Counter()
        if j == k:
            out[i, h] += 1
        if h == i:
            out[k, j] -= 1
        return [(a, v) for a, v in out.items() if v]

    def active(x, y, n, tilde):
        # Fix both output colours and expand in the ordered input colours.
        d = Counter()
        for edges in product(basis, repeat=n):
            first = edges[0]
            left = ad(x, first) if tilde else ad(first, x)
            right = ad(edges[-1][::-1], y)
            middle = ad(first[::-1], edges[1]) if n == 2 else [(None, 1)]
            for (a, v), (b, w), (c, z) in product(left, middle, right):
                d[a, b, c] += v * w * z
        return {t: k for t, k in d.items() if k}

    ratios = [Q(2)]
    for n in (1, 2):
        nonzero = 0
        for x, y in product(basis, repeat=2):
            new, old = active(x, y, n, True), active(x, y, n, False)
            assert new == {k: -v for k, v in old.items()}
            nonzero += len(old)
        native = (Q(1, 2), Q(-1, 12))[n - 1]
        ordered = (Q(1, 2), Q(1, 24))[n - 1]
        ratio = -(Q(-1, 2) ** n) * ordered / native
        ratios.append(ratio)
        print("fan", n, "matrix-unit coefficients, ordered/native:", nonzero, ratio)
    assert ratios == [2, Q(1, 2), Q(1, 8)]
    assert ratios[0] * ratios[2] == ratios[1] ** 2
    return ratios


def run():
    odd_slots()
    return colours()


if __name__ == "__main__":
    run()
