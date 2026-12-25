"""Weyl invariants on multiple commuting variables, independent of the adjoint paths."""

from collections import Counter
from functools import cache
from flint import fmpz_mat


@cache
def classes(kind):
    # reflections on simple-root coordinates
    A = {
        "F4": [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -2, 2, -1], [0, 0, -1, 2]],
        "D4": [[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]],
    }[kind]

    generators = []
    identity = fmpz_mat(4, 4, [i == j for i in range(4) for j in range(4)])
    for i in range(4):
        r = fmpz_mat(identity)
        for j in range(4):
            r[i, j] -= A[i][j]
        generators.append(r)
        assert r * r == identity
    todo = [identity]
    seen = set()
    pol = Counter()
    for g in todo:
        key = tuple(g.entries())
        if key in seen:
            continue
        seen.add(key)
        pol[tuple(int(x) for x in g.charpoly())[::-1]] += 1
        for s in generators:
            todo.append(g * s)
    assert len(seen) == {"F4": 1152, "D4": 192}[kind]
    return pol


@cache
def complete(p, n):
    if n < 0:
        return 0
    if not n:
        return 1
    return -sum(a * complete(p, n - i) for i, a in enumerate(p[1:], 1))


def mult(t, k):
    if len(t) > 4:
        return 0
    v = 0
    for p, m in classes(k).items():
        v += m * int(
            fmpz_mat(
                [
                    [complete(p, x - i + j) for j in range(len(t))]
                    for i, x in enumerate(t)
                ]
            ).det()
        )
    n = sum(classes(k).values())
    assert v >= 0 and v % n == 0
    return v // n
