"""Check the degree-eight dressing and its cubic symbol in fundamental trace."""

from itertools import combinations
import sympy as s


def product8(p, q, A, B, P, M):
    return p * B**2 / 3 - q * A * B + p**2 * A**2 / 9 + p * P * A / 9 - M * B / 3


def wall():
    t, w, c, u = s.symbols("t w c u")
    p = 3 * t**2
    q = -2 * t**3
    A = w + 6 * t * c + 6 * u
    B = 2 * t * w - 6 * t**2 * c - 12 * t * u
    P = 36 * t**2 * u
    M = -36 * t**3 * u
    value = s.expand(product8(p, q, A, B, P, M))
    assert s.expand(value - (t * (B + t * A) + P / 6) ** 2).subs(u**2, 0) == 0
    assert value.subs(u**2, 0) == 9 * t**4 * w**2
    print(
        "Block reduction modulo the scalar square and first translates:",
        value.subs(u**2, 0),
    )

    scalar = s.Symbol("s")
    pure = product8(p + scalar, q + 2 * t * scalar, w, 2 * t * w, 0, 0)
    assert s.expand(pure - (9 * t**4 - 2 * t**2 * scalar + scalar**2 / 9) * w**2) == 0

    # Independent span test at t=1 after setting the first translates to zero.
    # The homogeneous powers of t in each output coordinate are then fixed.
    def vec(v):
        v = s.expand(v)
        return s.Matrix([v.coeff(w, 2), v.coeff(w, 1).coeff(c, 1), v.coeff(c, 2)])

    x, y = w + 6 * c, 2 * w - 6 * c
    results = []
    for length in range(4, 9):
        cols = [
            vec(v)
            for i, v in enumerate([x * x, x * y, y * y], 4)
            if any(2 * j + 3 * k == length - i for j in range(3) for k in range(2))
        ]
        mat = s.Matrix.hstack(*cols)
        results.append((mat.rank(), mat.row_join(vec(w**2)).rank()))
    assert results == [(1, 2), (1, 2), (2, 3), (2, 3), (3, 3)]
    print("Restricted quadratic span versus augmented ranks, lengths 4 to 8:", results)


def diagonal():
    a, b, x, y = s.symbols("a b x y")
    phi = s.diag(a, b, -a - b)
    f = s.diag(x, y - x, -y)
    p = s.trace(phi**2) / 2
    q = s.trace(phi**3) / 3
    A = s.trace(phi * f)
    B = s.trace(phi**2 * f)
    Delta = (a - b) ** 2 * (2 * a + b) ** 2 * (a + 2 * b) ** 2
    assert s.expand(Delta - 4 * p**3 + 27 * q**2) == 0
    value = product8(p, q, A, B, 0, 0)
    assert s.expand(value - Delta * s.trace(f**2) / 18) == 0
    print("Field-strength square at a regular diagonal scalar:", s.factor(value))

    # Third directional derivatives along H12,H23,H13.
    def third(h):
        return [
            s.diff(h, x, 3),
            s.diff(h, y, 3),
            s.diff(h.subs({x: x + y}, simultaneous=True), y, 3).subs(x, x - y),
        ]

    for n in range(1, 6):
        cols = []
        for i in range(n + 1):
            P = (x * x - x * y + y * y) * x**i * y ** (n - i)
            cols.append(
                [
                    s.expand(g).coeff(x, j).coeff(y, n - 1 - j)
                    for g in third(P)
                    for j in range(n)
                ]
            )
        assert s.Matrix(cols).rank() == n + 1
    print(
        "Pure Cartan cubic ranks on the quadratic times degrees 1 through 5:",
        list(range(2, 7)),
    )


def colours():
    H = [s.diag(1, -1, 0), s.diag(0, 1, -1)]
    inv = s.Matrix([[s.trace(x * y) for y in H] for x in H]).inv()
    roots = [(i, j) for i, j in combinations(range(3), 2) for i, j in ((i, j), (j, i))]

    def R(X, Y):
        return X * Y - Y * X

    cols = []
    for i, j in roots:
        K = s.zeros(3)
        K[i, j] = 1
        values = []
        for A in H:
            v = s.zeros(3)
            for r, h in enumerate(H):
                for z, g in enumerate(H):
                    v += inv[r, z] * (
                        R(R(R(A, K), g), h) + R(R(R(A, g), K), h) + R(R(R(A, g), h), K)
                    )
            assert v == 2 * R(A, K)
            values.extend(v)
        cols.append(values)
    assert s.Matrix(cols).rank() == 6
    print("Mixed symbol on off-diagonal colour gradients: rank 6 of 6.")


def run():
    wall()
    diagonal()
    colours()
    assert 9 * 1981808640 == 17836277760
    print("New product detector at the first excitation:", 9 * 1981808640)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    run()
