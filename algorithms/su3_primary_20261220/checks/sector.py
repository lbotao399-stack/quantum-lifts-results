"""Unprojected free superfield checks on the singleton and every split before taking traces."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "comparison"))
from candidate import m  # noqa: E402


def norm(x):
    p, q, flavours = x
    return Fraction(factorial(p + q + len(flavours) - 1), factorial(p) * factorial(q))


def unit(x):
    return {(x,): 1}


def power(x):
    return x[0] + x[1] + len(x[2])


def action(y, op):
    result = Counter()
    odd = op[0] not in ("K", "E", "J") and not (op[0] == "D" and op[1] < 2)
    for w, c in y.items():
        for k, x in enumerate(w):
            if op[0] == "R":
                _, j, i = op
                f = ()
                if i in x[2]:
                    u = list(x)
                    u[j] += 1
                    u[2] = tuple(v for v in x[2] if v != i)
                    f = ((u[j] * (-1) ** sum(v > i for v in x[2]), (tuple(u),)),)
            else:
                f = m.operation(x, op)
                # Historical S uses the uniform negative of the right removal adjoint.
                if op[0] == "S":
                    f = tuple((-a, z) for a, z in f)
            for a, z in f:
                result[w[:k] + z + w[k + 1 :]] += c * a
            if odd and m.odd(x):
                c = -c
    return m.clean(result)


def bracket(x, a, b, sign=1):
    u = Counter(action(action(unit(x), a), b))
    for w, c in action(action(unit(x), b), a).items():
        u[w] += sign * c
    return m.clean(u)


def component(x, i, j):
    if i != j:
        return action(unit(x), ("E", i, j))
    return unit(x) if i in x[2] else {}


def test():
    letters = Counter()
    checked = Counter()
    for p, q, h in product(range(11), range(11), range(8)):
        flavours = tuple(i for i in range(3) if h >> i & 1)
        lev = 3 * (p + q) + 2 * len(flavours)
        if not 0 < lev <= 30:
            continue
        x = (p, q, flavours)
        letters[lev] += 1
        ops = []
        for i in range(3):
            ops.append((("D", i + 2, 0), ("S", i, 0)))
            for j in range(2):
                ops.append((("R", j, i), ("T", j, i)))
        for j in range(2):
            ops.append((("D", j, 0), ("K", j, 0)))
        for a, b in ops:
            for (z,), k in action(unit(x), a).items():
                assert norm(z) * k == norm(x) * action(unit(z), b)[x,], (
                    x,
                    a,
                    b,
                    k,
                    norm(z),
                    norm(x),
                    action(unit(z), b),
                )
                checked["radial adjoint"] += 1
            for c in (a, b):
                odd = c[0] != "K" and not (c[0] == "D" and c[1] < 2)
                u = bracket(x, c, ("Q", 0, 0), 1 if odd else -1)
                v = Counter()
                if c[0] == "D":
                    if odd:
                        z = (0, 0, (c[1] - 2,))
                        v[x, z] += 1
                        v[z, x] -= 1
                    else:
                        z = (int(c[1] == 0), int(c[1] == 1), ())
                        v[z, x] += 1
                        v[x, z] -= (-1) ** m.odd(x)
                assert u == m.clean(v), (x, c, u, v)
                checked["gauge or zero"] += 1
        for i, j in product(range(3), repeat=2):
            u = bracket(x, ("D", i + 2, 0), ("S", j, 0))
            v = Counter({(x,): power(x)}) if i == j else Counter()
            v.subtract(component(x, i, j))
            assert u == m.clean(v)
            checked["flavour translation"] += 1
            for r in range(2):
                u = bracket(x, ("D", i + 2, 0), ("R", r, j))
                assert u == (action(unit(x), ("D", r, 0)) if i == j else {})
                checked["dotted translation"] += 1
                for s in range(2):
                    u = bracket(x, ("T", r, i), ("R", s, j))
                    v = Counter(component(x, i, j)) if r == s else Counter()
                    if i == j and x[r]:
                        a = list(x)
                        a[r] -= 1
                        a[s] += 1
                        v[tuple(a),] += a[s]
                    assert u == m.clean(v)
                    checked["compact generators"] += 1
    print("singleton letters through level 30", sum(letters.values()))
    for k, x in sorted(checked.items()):
        print(k, x)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    test()
