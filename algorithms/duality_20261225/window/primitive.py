"""First mixed path, polarized two-factor determinant and analytic nonvanishing."""

from collections import defaultdict
from itertools import permutations
from math import factorial, prod
from pathlib import Path
import importlib.util
import sympy as sp

a = sp.Symbol("a")


def volume():
    # Marker pairing in exactly the H,E,F trace form.
    u = sp.symbols("u0:9")
    determinant = sp.Matrix(3, 3, u).det()
    gram = 2 * u[0] ** 2 + 2 * u[1] * u[2]
    for r in range(4, 11):
        source = sp.Poly(gram ** (r - 4) * determinant**3, *u)
        image = sp.Poly(gram ** (r - 4) * determinant**2, *u)
        assert source.total_degree() == 2 * r + 1
        value = 0
        for p in permutations(range(3)):
            sign = (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])
            b = source
            for i, j in enumerate(p):
                b = b.diff(u[3 * i + j])
            value += sign * b
        multiplier = 12 * (2 * r - 3)
        assert value == multiplier * image
        norm = sum(v * v * prod(map(factorial, m)) for m, v in image.terms())
        assert norm > 0
        print("mixed", r, -multiplier // 2, norm, 384 * norm)
    # The four exterior coefficients of the new two slots occur in LM LM order.
    x, y, z = sp.symbols("x y z")
    q = sp.Matrix([[x, y], [y, z]])
    v = 0
    for p in permutations(range(4)):
        if not (p[0] < 2 and p[2] < 2 and p[1] >= 2 and p[3] >= 2):
            continue
        n = (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])
        v += n * q[p[0], p[1] - 2] * q[p[2], p[3] - 2]
    assert sp.expand(v + 2 * q.det()) == 0
    assert 16 * sp.diff(q.det(), x, z) - 4 * sp.diff(q.det(), y, 2) == 24


def add(x, y):
    d = defaultdict(int, x)
    for key, n in y.items():
        d[key] += n
    return {key: c for key, n in d.items() if (c := sp.cancel(n)) != 0}


def scale(x, f):
    return {k: v * f for k, v in x.items()}


def content(p, i, second):
    # The five possible rows in this minor. The fifth row is empty in the
    # first starting diagram and of length two in the second.
    row = p[i]
    return [a - 2 * second, 1, 0, -1, 2 * second - 4][row] + p[:i].count(row)


def turn(x, i, second):
    ans = defaultdict(int)
    for p, b in x.items():
        m = sp.sympify(content(p, i + 1, second) - content(p, i, second))
        ans[p] += b / m
        if m not in (1, -1):
            t = p[:i] + (p[i + 1], p[i]) + p[i + 2 :]
            ans[t] += b * (1 - 1 / m)
    return add({}, ans)


def exchange(x, i, second):
    for j in list(range(i, 3)) + list(range(1, i - 1, -1)):
        x = turn(x, j, second)
    return x


def row(p, last, second):
    w = {p: sp.Integer(1)}
    w = add(w, turn(w, 0, second))
    w = add(w, scale(turn(w, 2, second), -1))
    m = {u: content(u, 3, second) * v for u, v in w.items()}
    quadratic = add(exchange(w, 0, second), exchange(w, 1, second))
    first = add(add(m, scale(quadratic, -1)), scale(exchange(w, 2, second), -1))
    keys = ((0, 0, 0),) if second else ((0, 4, 4), (4, 4, 0))
    entries = [
        sp.factor(x.get(k + (last,), 0)) for k in keys for x in [quadratic, first]
    ]
    assert all(not v.atoms(sp.Float) for v in entries)
    return entries


def minor():
    v = row((4, 4, 0, 1), 1, 0)
    w = row((0, 4, 0, 4), 0, 0)
    z = row((0, 4, 1, 4), 1, 0)
    last = row((0, 0, 0, 1), 1, 1)
    assert not last[0]
    m = sp.diag(sp.Matrix([v, w, z])[:, [0, 1, 3]], last[1])
    value = sp.factor(m.det())
    assert (
        sp.cancel(
            value - 60 * a**3 * (a + 3) * (a + 5) ** 2 / ((a - 1) ** 3 * (a + 4) ** 3)
        )
        == 0
    )
    for i, line in enumerate(m.tolist()):
        print("row", i + 1, *line)
    print("det", value)
    return m


def rational():
    # The full earlier exchange recursion, with opposite seminormal choices.
    path = (
        Path(__file__).resolve().parents[2] / "so9_sp4_window_20261221" / "products.py"
    )
    spec = importlib.util.spec_from_file_location("old", path)
    z = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(z)
    for r in range(5, 16):
        x = 2 * r - 4
        first = (x, 2, 2, 2)
        second = (x - 2, 2, 2, 2, 2)
        v, w = (x, 2, 2, 2, 2), (x + 1, 2, 2, 2, 1)
        target = (x + 1, 2, 2, 2, 2)
        for z.dual in (True, False):
            ranks = []
            for start, mid in [(first, v), (first, w), (second, v)]:
                vec = z.pairseed({start: 1}, mid)[0]
                for i, b in z.grow(mid):
                    for j, u in z.grow(b):
                        if i == j:
                            continue
                        t = {(s, p + (i, j), h): k for (s, p, h), k in vec.items()}
                        t = z.inc(t.copy(), z.swap(t, 2), -1)
                        if not t:
                            continue
                        test = z.lower(t)
                        for idx in range(len(u)):
                            h = list(u)
                            h[idx] -= 1
                            if not h[-1]:
                                h.pop()
                            if tuple(h) != target:
                                continue
                            ans = {
                                (s, p[:-1], b): k
                                for (s, p, b), k in test.items()
                                if p[-1] == idx
                            }
                            if ans:
                                ranks.append(ans)
                rank = len(z.comp(ranks))
                assert rank == (4 if start == second else (1 if mid == v else 3))
    print("both seminormal conventions, ranks 5 through 15, product ranks 1 3 4")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    volume()
    minor()
    rational()
