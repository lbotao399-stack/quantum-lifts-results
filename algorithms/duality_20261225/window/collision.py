"""The missing upper bound on the five-row multiplicity at excess one."""

from functools import cache
from itertools import permutations
from math import factorial

from scalars import strips, even


@cache
def count(t, sizes):
    if not sizes:
        return even(t)
    return sum(count(u, sizes[1:]) for u in strips(t, sizes[0]))


def high(t):
    return tuple(
        count(t, a + (k, 1)) - count(t, a + (k + 1,))
        for a, k in [((), 2), ((), 4), ((4,), 2)]
    )


def sign(v):
    if sorted(v) != list(range(1, len(v) + 1)):
        return 0
    return (-1) ** sum(x > y for i, x in enumerate(v) for y in v[i + 1 :])


def detector(r):
    # All ways of choosing the pair that meets the translated quadratic.
    # The two remaining singletons are symmetrized. Keep the copies of
    # the first label distinct when summing over the other pure pairs.
    pure = [2, 3, 4] + [1] * (r - 4)
    total = 0
    for i, u in enumerate(pure):
        for x, y in [(u, 1), (1, u)]:
            if y != 1:
                continue
            for p in permutations(pure[:i] + pure[i + 1 :]):
                if any(b != 1 for b in p[2:]):
                    continue
                total += 4 * sign((u, 1, 5, p[0], p[1])) * sign((x, p[0], p[1], p[2]))
    return total


def audit():
    for r in range(5, 21):
        t = (2 * r - 3, 2, 2, 2, 2)
        u = (2 * r - 6, 2, 2, 2, 1)
        assert u in set(strips(t, 4))
        assert high(t) == (1, 1, 4)
        if r < 11:
            value = detector(r)
            assert value == 24 * factorial(r - 4)
            print("five-row collision", r, *high(t), value)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    audit()
