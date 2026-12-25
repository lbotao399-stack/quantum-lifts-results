"""Direct extreme coefficient on the public R-007 polynomial in three colours."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import permutations, product
from math import prod

from cartesian import clean, data, sign


def source3():
    terms = data(
        "dot-r007-exact-input/phase34-public-q0-q1-replay.zip",
        "1f2d7e10b7e25ad5cd2f0213f577566f636e92343f25f32334a1eada58e38fa4",
        "q0-certificate/source/dmk_o330_hw.json",
        "8bee15e4f741312ca2c05e711b6aec8afcd69fe47dddf78e7671a05f5bab9f34",
    )["terms"]
    assert len(terms) == 6139
    out = []
    ops = [3, 4, 5, 3, 3]
    for coeff, word in terms:
        flat = sum(word, [])
        assert len(flat) == 10 and all(0 <= h <= 5 for h in flat)
        fermions = [x for x in flat if x >= 3]
        if sorted(fermions) != sorted(ops):
            continue
        assert flat.count(0) == 5
        out.append(
            (
                word,
                [
                    (p, Fraction(coeff) * sign(p))
                    for p in permutations(range(5))
                    if [ops[i] for i in p] == fermions
                ],
            )
        )
    assert len(out) == 49
    return out


def unit(i, j):
    return ((i, j, 1),)


def mul(a, b):
    out = Counter()
    for i, j, x in a:
        for k, h, y in b:
            if j == k:
                out[i, h] += x * y
    return tuple((i, j, x) for (i, j), x in out.items() if x)


@cache
def trace(w):
    z = w[0]
    for k in w[1:]:
        z = mul(z, k)
        if not z:
            return 0
    return sum(x for i, j, x in z if i == j)


UNITS = tuple(product(range(3), repeat=2))
PLUS = (0, 1)
MINUS = (1, 0)


def tensor(words, values):
    """For five exterior inputs take the coefficient with the active three first."""
    scalar = tuple((i, i, c) for i, c in enumerate(values))
    out = Counter()
    for cols in product(UNITS, repeat=3):
        args = [unit(*c) for c in cols + (PLUS, MINUS)]
        for w, choices in words:
            for p, c in choices:
                it = iter(p)
                v = 1
                for tr in w:
                    v *= trace(tuple(scalar if not x else args[next(it)] for x in tr))
                    if not v:
                        break
                out[cols] += v * c
    return clean(out)


def ad(a, b):
    (i, j), (k, h) = a, b
    if j == k:
        yield (i, h), 1
    if i == h:
        yield (k, j), -1


def direct(t):
    """All labelled paths and both dotted orientations, without using diagonal support."""
    out = 0
    for a, b, phase in [(PLUS, MINUS, 1), (MINUS, PLUS, -1)]:
        for x, y in product(UNITS, repeat=2):
            for (u, i), (v, j), (w, k) in product(
                ad(x, a), ad(x[::-1], y), ad(y[::-1], b)
            ):
                out += (
                    phase
                    * i
                    * j
                    * k
                    * sum(t.get(p, 0) for p in permutations((u, v, w)))
                )
    # The input psi_2 phase and the exterior sign of (23,13,12) cancel.
    return Fraction(-out, 3)


def check():
    words = source3()

    def value(t, h):
        full = tensor(words, (t + h, t - h, -2 * t))
        assert all(all(i == j for i, j in p) for p in full)
        root = sum(v * prod((-1, 1, 0)[i] for i, j in p) for p, v in full.items())
        assert root == 1152 * t * h * h * (9 * t * t + h * h)
        assert direct(full) == -4 * root
        return root

    for t in range(6):
        value(t, 1)
    assert value(Fraction(1, 2), Fraction(1, 2)) == 360
    assert value(Fraction(3, 2), Fraction(-1, 2)) == 8856
    print(
        "R-007 source terms, retained terms, homogeneous degree-five checks",
        6139,
        len(words),
        6,
    )
    print("Direct Q2 in the two diagonal tests", -4 * 360, -4 * 8856)


if __name__ == "__main__":
    check()
