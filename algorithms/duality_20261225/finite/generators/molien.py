"""Exact character identities for rotations and their binary preimages."""

from sympy import Matrix, Rational, S, cancel, diff, factor, sqrt, symbols
from counts import KLEIN
from groups import ROTATIONS

t, x, y, z = symbols("t x y z")


def classes(s):
    yield 1, S(2)
    for order, n in ROTATIONS[s].items():
        if order == 5:
            for sign in (1, -1):
                yield n // 2, (-1 + sign * sqrt(5)) / 2
        else:
            yield n, {2: -2, 3: -1, 4: 0}[order]


def character(s):
    scalar = vector = binary = cubic = S.Zero
    size = 0
    for count, c in classes(s):
        size += count
        h = 1 / ((1 - t) * (1 - c * t + t**2))
        even = (h + h.subs(t, -t)) / 2
        scalar += count * even
        vector += count * (1 + c) * even
        cubic += count * (1 + c + (c * c - 1) + (c**3 - 2 * c))
        binary += count * (1 + t**2) / (1 - c * t**2 + t**4)
    a, b, r = KLEIN[s]
    assert cancel(binary - size * (1 + t**r) / ((1 - t**a) * (1 - t**b))) == 0
    if s == "T":
        f = (1 - t**2) * (1 - t**4) * (1 - t**6)
        assert cancel(scalar - size * (1 + t**6) / f) == 0
        assert cancel(vector - size * t**2 / (1 - t**2) ** 3) == 0
        assert cubic == size
    else:
        a, b = (4, 6) if s == "O" else (6, 10)
        f = (1 - t**2) * (1 - t**a) * (1 - t**b)
        assert cancel(scalar - size / f) == 0
        assert cancel(vector - size * (t**a + t**b + t ** (a + b - 2)) / f) == 0
        assert cubic.expand() == 0
    print(
        s,
        "orders",
        size,
        2 * size,
        "invariant cubics",
        int((cubic / size).expand()),
        "binary degrees",
        KLEIN[s],
    )


def jacobian(s):
    u, v, w = x, y, z
    if s == "O":
        f = [sum(a**d for a in (u, v, w)) for d in (2, 4, 6)]
    else:
        phi = (1 + sqrt(5)) / 2
        f = [x * x + y * y + z * z] + [
            sum(
                (a + k * phi * b) ** d
                for a, b in ((x, y), (y, z), (z, x))
                for k in (1, -1)
            )
            for d in (6, 10)
        ]
    matrix = Matrix([[diff(a, b) for b in (x, y, z)] for a in f])
    m = matrix.subs({x: 1, y: 2, z: 3}).applyfunc(lambda c: c.expand())
    d = factor(m.det(), extension=sqrt(5))
    assert d != 0
    print(s, "Jacobian at (1,2,3)", d)


def check_binary():
    # The dihedral preimage is a cyclic group of order 2n plus 2n
    # elements with eigenvalues i,-i. Here u stands for t^(2n).
    u = symbols("u")
    average = ((1 + u) / ((1 - t * t) * (1 - u)) + 1 / (1 + t * t)) * Rational(1, 2)
    assert cancel(average - (1 + u * t**2) / ((1 - t**4) * (1 - u))) == 0
    print("Binary dihedral series identity passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    for s in ("T", "O", "I"):
        character(s)
        if s != "T":
            jacobian(s)
    check_binary()
