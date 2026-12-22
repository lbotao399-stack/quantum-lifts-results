"""Direct two-loop test on an invariant cochain. All trace units cancel."""

from fractions import Fraction as F
from itertools import permutations, product


def sign(u):
    return (-1) ** sum(a > b for j, a in enumerate(u) for b in u[j + 1 :])


def path_weight(p):
    edges = [(3 * p[i] + f, 3 * p[i + 1] + f) for i in range(2) for f in range(3)]
    odd = 0
    for bits in product(range(2), repeat=6):
        labels = [pair[k] for pair, k in zip(edges, bits)]
        if sorted(labels) == [1, 2, 3, 5, 6, 7]:
            odd += sign(labels) * (-1) ** sum(bits)
    assert odd == -sign(p)
    # Integrate -4 t1 t2 t4 on the two intervals times the last triangle.
    integral = -4 * F(1, 2) ** 2 * (F(1, 2) - F(1, 3))
    return odd * sign(p) * integral / 2


def E(i, j):
    return {(i, j): 1}


def add(*matrices):
    z = {}
    for m in matrices:
        for k, x in m.items():
            z[k] = z.get(k, 0) + x
    return {k: x for k, x in z.items() if x}


def scale(x, m):
    return {k: x * y for k, y in m.items() if x * y}


def mul(m, n):
    return add(
        *(
            {(i, k): x * y}
            for (i, j), x in m.items()
            for (h, k), y in n.items()
            if j == h
        )
    )


def bracket(m, n):
    return add(mul(m, n), scale(-1, mul(n, m)))


def tr(m, n):
    return sum(x * n.get((j, i), 0) for (i, j), x in m.items())


def skew(i, j):
    return add(E(i, j), scale(-1, E(j, i)))


def block(n, i, j):
    return add(E(i, j), scale(-1, E(n + j, n + i)))


def pairs(family, n):
    if family == "SO":
        for i in range(n):
            for j in range(i):
                a = skew(i, j)
                yield a, scale(F(-1, 2), a)
    elif family == "Sp":
        for i, j in product(range(n), repeat=2):
            yield block(n, i, j), scale(F(1, 2), block(n, j, i))
            if i <= j:
                a, b = E(i, n + j), E(n + i, j)
                if i != j:
                    a, b = add(a, E(j, n + i)), add(b, E(n + j, i))
                yield a, scale(F(1, 1 + (i != j)), b)
                yield b, scale(F(1, 1 + (i != j)), a)
    else:
        assert family == "SU"
        unit = add(*(E(i, i) for i in range(n)))
        for i, j in product(range(n), repeat=2):
            if i != j:
                yield E(i, j), E(j, i)
            elif i < n - 1:
                yield (
                    add(E(i, i), scale(-1, E(n - 1, n - 1))),
                    add(E(i, i), scale(F(-1, n), unit)),
                )


def component(u, v, z, dual):
    out = 0
    for p in permutations(range(3)):
        weight = path_weight(p)
        assert weight == F(1, 12)
        for a, b in dual:
            t = (a, b, z)
            # The two ordered output colours have opposite Grassmann signs.
            for x, y, c in ((u, v, 4), (v, u, -4)):
                for j in p:
                    x = bracket(x, t[j])
                out += weight * c * tr(x, y)
    return out


def check(family, n):
    dual = list(pairs(family, n))
    for i, (a, _) in enumerate(dual):
        for j, (_, b) in enumerate(dual):
            assert tr(a, b) == int(i == j)
    if family == "SO":
        C = n - 2
        u, z, v = skew(0, 1), skew(1, 2), skew(0, 2)
    else:
        C = 2 * (n + 1) if family == "Sp" else 2 * n
        make = E if family == "SU" else lambda i, j: block(n, i, j)
        u, z, v = make(0, 1), make(1, 2), make(2, 0)
    for x, _ in dual:
        assert add(*(bracket(bracket(x, a), b) for a, b in dual)) == scale(C, x)
    invariant = tr(bracket(u, z), v)
    assert invariant
    actual = component(u, v, z, dual)
    assert actual == F(10, 3) * C * invariant
    print(
        family,
        n,
        "basis",
        len(dual),
        "Casimir in trace units",
        C,
        "bracket",
        invariant,
        "ordered",
        actual,
    )
    return actual


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for family, m, n in [("SO", 9, 7), ("Sp", 4, 3), ("SU", 4, 3)]:
        delta = check(family, m) - check(family, n)
        assert delta
        print("defect", delta)
