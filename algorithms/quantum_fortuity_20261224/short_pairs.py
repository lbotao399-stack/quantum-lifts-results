"""Short trace columns for the sum of cubes. Native phases as in CUBIC.md."""

from fractions import Fraction
from itertools import combinations_with_replacement, product

from birth import spin_zero, substitute
from couplings import add
from fermat import combination, scaled
from leigh import derivative, multiply
from products18 import phases, closed
from singlets import rotate
from traces18 import reverse, rank, modulo, integral

FLAVOURS = range(3)
BILINEARS = tuple(combinations_with_replacement(FLAVOURS, 2))


def words(*terms):
    """Each space separates two traces. Each sign appends a divided derivative."""
    return combination(terms, check=False)


def plus(x, k, y):
    return add(dict(x), k, y)


def parity(x, sign):
    y = dict(x)
    for w, c in x.items():
        v, s = reverse(w)
        add(y, sign * s * c, {v: 1})
    return scaled(Fraction(1, 2), y)


def gain(base, columns):
    return rank(modulo(base, [integral(v) for v in columns]))


def order(i):
    return i, (i + 1) % 3, (i + 2) % 3


def scalar(i, j):
    return words((1, "XYZ"[i] + "XYZ"[j]))


S = words((1, "L-L+"))


def G(i, dot=1):
    return words((1, "XYZ"[i] + ("L+" if dot == 1 else "L-")))


def curl(x):
    """Plus derivative of the lowered component minus minus derivative of x."""
    return plus(derivative(rotate(x, False), 1), -1, derivative(x, 2))


def doublet_pair(i, j):
    return plus(multiply(G(i, 2), G(j)), 1, multiply(G(j, 2), G(i)))


def W(i):
    return substitute(words((12, "XXXA"), (-7, "XX XA")), order(i))


def V(i):
    v = words((4, "XA XL+"), (3, "XX AL+"), (-12, "XXAL+"))
    return parity(substitute(v, order(i)), -1)


def V1(i):
    v = words((-96, "XL-L++"), (-30, "XL+L+-"), (-78, "XL+-L+"))
    v = parity(substitute(v, order(i)), -1)
    return plus(v, Fraction(-1, 3), rotate(rotate(v, True), False))


def M(i, j, spectator=None):
    """Half the polarization coefficient for a mixed pair."""
    if spectator is None:
        spectator = next(k for k in FLAVOURS if k not in (i, j))
    assert spectator not in (i, j)
    if i == j:
        v = words((6, "XYXB"), (-1, "XX YB"), (6, "XXYB"), (-6, "XY XB"))
        return parity(substitute(v, (i, spectator, 3 - i - spectator)), 1)
    v = words(
        (3, "XBZY"),
        (3, "XZYB"),
        (-3, "XB YZ"),
        (-1, "XZ YB"),
        (-3, "XY ZB"),
        (3, "XYZB"),
        (3, "XYBZ"),
    )
    return parity(substitute(v, (i, spectator, j)), 1)


def mixed(i, j):
    assert i != j
    v = words((4, "XY XA"), (3, "XX YA"), (-12, "XXYA"))
    return parity(substitute(v, (i, j, 3 - i - j)), 1)


def L(i, j, spectator=None):
    v = scaled(-1, W(i)) if i == j else mixed(i, j)
    return plus(v, 2, M(i, j, spectator))


def H(i, j):
    if i == j:
        return plus(W(i), 2, M(i, j))
    t = words((1, "XYXA"), (-1, "XXYA"))
    v = parity(substitute(t, (i, j, 3 - i - j)), 1)
    return plus(plus(mixed(i, j), -12, v), 4, M(i, j))


def lower_correction(i, j, kind):
    """Coefficients of hbar c1/c0. The opposite spin components cancel."""
    if i == j:
        a, b, c = {"L": (-44, 8, 96), "H": (92, -104, -288)}[kind]
        v = words((a, "XXL+-"), (b, "XX-L+"), (c, "AL-L+"))
        v = substitute(v, order(i))
    else:
        k = {"L": -2, "H": -14}[kind]
        v = words((k, "XY-L+"), (k, "XL-Y+"), (-k, "XY+L-"), (-k, "XL+Y-"))
        v = substitute(v, (i, j, 3 - i - j))
    return spin_zero(parity(v, 1))


def products(d, g, h, y, ph, cap):
    """Every ordinary leading split, retaining all legs through order cap."""
    for a in range(2, y // 2 + 1):
        for i, j, k in product(range(d + 1), range(g + 1), range(h + 1)):
            if i + j + k < a or d - i + g - j + h - k < y - a:
                continue
            for f in phases(i):
                z = tuple((x - b) % 3 for x, b in zip(ph, f, strict=True))
                for u in closed(i, j, k, a, f, True, cap):
                    for v in closed(d - i, g - j, h - k, y - a, z, True, cap):
                        w = multiply(u, v)
                        if w:
                            yield w
