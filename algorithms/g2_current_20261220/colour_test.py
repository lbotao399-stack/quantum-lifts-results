"""Integral colour checks on sl(3) + its natural module and dual."""

from functools import cache
from itertools import permutations, product
from flint import fmpz_mat

# Off-diagonal E_ij, H_12, H_23, the three columns and the three rows.
g = range(14)
ijk = range(3)
off = [(i, j) for i, j in product(ijk, repeat=2) if i != j]


def unpack(x):
    a = [[0] * 3 for i in ijk]
    for (i, j), n in zip(off, x):
        a[i][j] = n
    a[0][0], a[1][1], a[2][2] = x[6], x[7] - x[6], -x[7]
    return a, x[8:11], x[11:]


def cross(u, v, i):
    return u[i - 2] * v[i - 1] - u[i - 1] * v[i - 2]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def act(a, x, i):
    return dot(a[i], x)


def right(x, a, i):
    return sum(x[j] * a[j][i] for j in ijk)


def raw(x, y):
    a, u, h = unpack(x)
    b, v, f = unpack(y)

    def entry(i, j):
        ab = sum(a[i][k] * b[k][j] - b[i][k] * a[k][j] for k in ijk)
        z = 3 * (u[i] * f[j] - v[i] * h[j])
        return ab + z - (dot(u, f) - dot(v, h)) * (i == j)

    assert sum(entry(i, i) for i in ijk) == 0
    r = [entry(i, j) for i, j in off] + [entry(0, 0), -entry(2, 2)]
    r += [act(a, v, i) - act(b, u, i) - 2 * cross(h, f, i) for i in ijk]
    r += [right(h, b, i) - right(f, a, i) + 2 * cross(u, v, i) for i in ijk]
    return tuple(r)


def form(x, y):
    a, u, h = unpack(x)
    b, v, f = unpack(y)
    return sum(a[i][j] * b[j][i] for i, j in product(ijk, repeat=2)) + 3 * (
        dot(u, f) + dot(v, h)
    )


e = [tuple(int(i == j) for j in g) for i in g]
br = [[raw(x, y) for y in e] for x in e]
metric = [[form(x, y) for y in e] for x in e]


@cache
def L(x, y):
    w = [0] * 14
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                if b:
                    for k, c in enumerate(br[i][j]):
                        w[k] += a * b * c
    return tuple(w)


@cache
def pair(x, y):
    return form(x, y)


def algebra():
    assert fmpz_mat(metric).det() != 0
    for x, y, z in product(e, repeat=3):
        assert all(
            i + j + k == 0
            for i, j, k in zip(L(x, L(y, z)), L(y, L(z, x)), L(z, L(x, y)))
        )
        assert pair(L(x, y), z) == pair(x, L(y, z))
    for i, j in product(g, repeat=2):
        assert L(e[i], e[j]) == tuple(-a for a in br[j][i])
        assert sum(L(e[i], br[j][k])[k] for k in g) == 8 * metric[i][j]
    # Exhibit two scalar spectator values whose Lie words span the algebra.
    u = tuple(int(i == 6) + 4 * int(i == 7) for i in g)
    v = tuple(int(i not in (6, 7)) for i in g)
    span = [u, v]
    while len(span) < 14:
        n = len(span)
        for x in span[:]:
            for y in (u, v):
                w = L(x, y)
                if fmpz_mat(span + [w]).rank() > len(span):
                    span.append(w)
        assert len(span) > n
    print(
        "Jacobi and invariance",
        14**3,
        "Killing form",
        8,
        "spectator minor",
        fmpz_mat(span).det(),
    )


def trees():
    tests = [
        (0, 0, 2, 2, 6),
        (0, 0, 2, 3, 4),
        (0, 0, 2, 6, 2),
        (0, 1, 2, 2, 5),
        (0, 2, 0, 2, 6),
        (0, 2, 0, 3, 4),
    ]
    rows = []
    for t in tests:
        x, y, z, u, v = (e[i] for i in t)
        rows.append(
            [pair(v, L(a, L(b, L(c, u)))) for a, b, c in permutations((x, y, z))]
        )
    assert fmpz_mat(rows).det() == 128
    print("five-leg colour minor", fmpz_mat(rows).det())


def response(z, x, y, t):
    return pair(L(x, z), L(y, L(z, t))), pair(L(y, z), L(x, L(z, t)))


def probes():
    a = response(e[0], e[6], e[2], e[2])
    z, s, t, u = e[0], e[2], e[1], e[4]
    b = tuple(
        map(
            sum,
            zip(
                *(
                    response(z, s, L(j, k), i)
                    for i, j, k in ((s, t, u), (t, u, s), (u, s, t))
                )
            ),
        )
    )
    assert (a, b) == ((4, 0), (-1, 1))
    print("field strength probes", a, b, "determinant", fmpz_mat([a, b]).det())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions")
    algebra()
    trees()
    probes()
