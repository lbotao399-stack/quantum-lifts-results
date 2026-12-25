"""Cross-check every weight by horizontal/vertical strips and six binary choices."""

from collections import Counter
from functools import cache
from itertools import product


@cache
def remove(t, vertical):
    if vertical:
        bounds = [1] * len(t)
    else:
        bounds = [x - y for x, y in zip(t, t[1:] + (0,))]
    out = []
    for boxes in product(*(range(i + 1) for i in bounds)):
        s = [a - b for a, b in zip(t, boxes)]
        if all(a >= b for a, b in zip(s, s[1:])):
            out.append((sum(boxes), tuple(i for i in s if i)))
    return out


@cache
def weights(t, step=0):
    if step == 5:
        return Counter({(): 1}) if not t else Counter()
    z = Counter()
    for k, s in remove(t, step < 2):
        for u, m in weights(s, step + 1).items():
            z[(k,) + u] += m
    return z


def run():
    src = weights((6, 6, 6))
    first = weights((5, 5, 5, 2))
    dst = weights((4, 4, 4, 2, 2))
    shifted = Counter()
    for choices in product((0, 1), repeat=6):
        a, b = choices[:3], choices[3:]
        q = tuple(6 - x - y for x, y in zip(a, b))
        shifted[(sum(a), sum(b)) + q] += 1
    assert shifted == src
    assert len(src) == 54 and Counter(src.values()) == {1: 46, 2: 6, 3: 2}
    ranks, sizes = Counter(), Counter()
    for (u, v, i, j, k), m in src.items():
        level = 3 * (u + v) + 2 * (i + j + k)
        ranks[level] += m
        sizes[level] += 1
        for h, w in enumerate((first, dst), 1):
            assert w[u + h, v + h, i - h, j - h, k - h] == m
    assert sum(src.values()) == sum(first.values()) == sum(dst.values()) == 64
    assert [ranks[k] for k in range(36, 43)] == [1, 6, 15, 20, 15, 6, 1]
    print("level, weights, components", [(k, sizes[k], ranks[k]) for k in sorted(ranks)])


if __name__ == "__main__":
    run()
