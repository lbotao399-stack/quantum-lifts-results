"""Independent ordinary and pinned-transpose traces of adjoint cycle types."""

from collections import Counter
from functools import cache
from itertools import permutations, product

roots = [(i, j) for i in range(5) for j in range(5) if i != j]


def denominators():
    ordinary = {}
    for v in permutations(range(5)):
        inversions = sum(v[i] > v[j] for i, j in roots if i < j)
        ordinary[tuple(i - k for i, k in enumerate(v))] = (-1) ** inversions
    fixed = Counter({(0, 0): 1})
    for i, j in [(1, -1), (1, 1), (2, 0), (0, 2)]:
        for (a, b), m in list(fixed.items()):
            fixed[a + i, b + j] -= m
    fixed = {w: m for w, m in fixed.items() if m}
    assert len(ordinary) == 120 and len(fixed) == 8
    return ordinary, fixed


ordinary, fixed = denominators()


@cache
def coeff(c, w):
    if not c:
        return int(not any(w))
    if sum(abs(x) for x in w) > 2 * sum(c):
        return 0
    z = 4 * coeff(c[1:], w)
    for i, j in roots:
        v = list(w)
        v[i] += c[0]
        v[j] -= c[0]
        z += coeff(c[1:], tuple(sorted(v)))
    return z


@cache
def paired(c):
    if not c:
        return {(0, 0): 1}
    k = c[0]
    out = Counter()
    # Each matrix unit is acted on by minus transpose and reversal.
    # Only a fixed matrix unit contributes to an odd power.
    weights = [(1, 0), (0, 1), (0, 0), (0, -1), (-1, 0)]
    chars = Counter({(0, 0): -((-1) ** k)})
    for i, j in product(range(5), repeat=2):
        if k % 2 and i + j != 4:
            continue
        q = tuple(k * (a - b) for a, b in zip(weights[i], weights[j]))
        chars[q] += (-1) ** k
    for (a, b), n in paired(c[1:]).items():
        for (u, v), m in chars.items():
            out[a + u, b + v] += n * m
    return out


@cache
def colour(c, sign):
    c = tuple(sorted(c, reverse=True))
    a = sum(m * coeff(c, tuple(sorted(w))) for w, m in ordinary.items())
    weight = paired(c)
    b = sum(m * weight.get((2 * i, 2 * j), 0) for (i, j), m in fixed.items())
    assert not (a + sign * b) % 2
    return (a + sign * b) // 2
