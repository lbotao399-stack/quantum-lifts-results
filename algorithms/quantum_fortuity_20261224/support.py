"""Adjoint annihilator of the last nonzero scalar multiple. See SUPPORT.md."""

from fractions import Fraction
from math import comb, factorial

from cayley import collect, letter
from couplings import add
from fermat import action, tree
from powers18 import rising
from traces18 import echelon, integral, modulo
from words22 import antisym, clear, words
from leigh import odd, split


def fundamental(n, *names):
    """Antisymmetrize N+1 lines with odd signs in the stated argument order."""
    blocks = tuple(tuple(map(letter, name)) for name in names)
    blocks += ((letter("X"),),) * (n + 1 - len(blocks))
    swaps = sum(
        odd(v) and odd(w) and v > w
        for i, v in enumerate(blocks)
        for w in blocks[i + 1 :]
    )
    return {w: (-1) ** swaps * c for w, c in antisym(tuple(sorted(blocks))).items()}


def relation(n):
    z = {}
    for c, v in ((2, "XXA"), (-3, "XAX"), (1, "AXX")):
        add(z, c * (n - 1), fundamental(n, v, "A", "Y"))
    for c, v in ((1, "XYA"), (-2, "XAY"), (2, "YXA"), (-2, "YAX"), (1, "AXY")):
        add(z, c, fundamental(n, v, "A"))
    add(z, -2, fundamental(n, "XAA", "Y"))
    return z


def coefficient(q):
    n = 2 * q
    b = (-1) ** (q - 1) * rising(3, q - 1) / rising(Fraction(9, 2), q - 1)
    assert (
        sum(
            Fraction((-1) ** i * comb(q, i) * (q - i))
            * rising(Fraction(3, 2), q - i - 1)
            / rising(Fraction(9, 2), q - i - 1)
            for i in range(q)
        )
        == q * b
    )
    return Fraction(factorial(n - 1) * q * (n + 5), 2 * n ** (q - 1)) * b


def check(q):
    n = 2 * q
    z = relation(n)
    assert not action(z, n, tree)
    target = collect(
        [
            (1, "XX " * (q - 2) + "XXAXA XY"),
            (Fraction(1, n), "XX " * (q - 1) + "XAA XY"),
        ]
    )
    slots = tuple(sorted(map(letter, "X" * (n - 2) + "YAAA")))
    pivots = echelon(integral(split(w, n, None, 1)) for w in words(slots))
    assert modulo(pivots, [integral(target)])
    c = coefficient(q)
    assert not modulo(pivots, [integral(add(z, -c, target))])
    print("Support", n, "tree rank", len(pivots), "coefficient", c, flush=True)
    clear()


if __name__ == "__main__":
    for q in range(2, 65):
        assert coefficient(q)
    for q in range(2, 7):
        check(q)
