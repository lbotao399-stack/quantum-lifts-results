"""Small colour minors fixing the relevant one-loop tensor from the Konishi input."""

from itertools import product

from fermat import action, loop, scaled, tree
from flint import fmpz_mat
from short_pairs import plus, words


def unit(i, j):
    m = fmpz_mat(3, 3)
    m[i, j] = 1
    return m


def tr(m):
    return int(sum(m[k, k] for k in range(3)))


def bracket(x, y):
    return x * y - y * x


def basis():
    return [unit(i, j) for i, j in product(range(3), repeat=2) if i != j] + [
        unit(0, 0) - unit(1, 1),
        unit(1, 1) - unit(2, 2),
    ]


def even(x, y, u, v):
    return [tr(bracket(x, u) * bracket(y, v)), tr(bracket(y, u) * bracket(x, v))]


def odd(x, y, u, v):
    return [tr(bracket(x, y) * (u * v + v * u)), tr(x * u * y * v - y * u * x * v)]


def join(x, y, u, v, w):
    return [
        a + b for a, b in zip(odd(x, y, u, bracket(v, w)), odd(x, y, v, bracket(u, w)))
    ]


def ghosts(x, y, u, v, w):
    # Highest vector L_+ L_+- -2 L_- L_++.
    # w is the minus-dotted output and u,v carry plus.
    return [
        a - b - 2 * c
        for a, b, c in zip(
            even(x, y, u, bracket(v, w)),
            even(x, y, v, bracket(u, w)),
            even(x, y, w, bracket(u, v)),
        )
    ]


def scalar(s, t, r, z, w, f):
    def pair(z, w):
        if f == 0:
            return even(s, t, z, bracket(w, t))
        return [
            sum(col)
            for col in zip(
                *[
                    even(s, bracket(a, b), z, bracket(w, c))
                    for c, a, b in ((s, t, r), (t, r, s), (r, s, t))
                ]
            )
        ]

    return [a + b for a, b in zip(pair(z, w), pair(w, z))]


def run():
    b = basis()
    for fun, indices, det in [
        (scalar, ((0, 1, 2, 2, 4, 1), (0, 2, 0, 0, 6, 0)), 4),
        (join, ((0, 1, 2, 2, 5), (0, 2, 0, 3, 4)), 2),
        (ghosts, ((0, 0, 2, 3, 4), (0, 2, 0, 3, 4)), -6),
    ]:
        a = [fun(*(b[i] for i in s[:5]), *s[5:]) for s in indices]
        assert fmpz_mat(a).det() == det
        print("Open-colour test", fun.__name__, a, "det", det)
    tests = [
        words((1, "XF")),
        words((1, "XF YY")),
        words((1, "XF XYZ"), (-1, "XF XZY")),
        words((1, "AY AZ")),
        words((1, "A+Y XX")),
        words((1, "AY X+Z")),
        words((1, "FY L+Z")),
    ]
    for n in (4, 5, 8):
        assert action(words((1, "AX")), n, loop) == scaled(4 * n, words((1, "L-L+")))
        for v in tests:
            x = action(action(v, n, tree), n, loop)
            y = action(action(v, n, loop), n, tree)
            assert not plus(x, 1, y)
    print("Ordered split and triangle anticommute on all seven tests at 4,5,8")
