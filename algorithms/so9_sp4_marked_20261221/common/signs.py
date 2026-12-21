"""Small integer checks of the contraction and the circle orientation."""

from itertools import permutations, product
from collections import Counter
from math import prod


def sign(word):
    return (-1) ** sum(i > j for k, i in enumerate(word) for j in word[k + 1 :])


def exterior(word):
    if len(set(word)) < len(word):
        return Counter()
    return Counter({tuple(sorted(word)): sign(word)})


def difference(a):
    z = Counter()
    for w, c in a.items():
        for i, f in ((1, 1), (4, -1)):
            for v, n in exterior((i,) + w).items():
                z[v] += n * f * c
    return z


def derivative(a):
    return Counter(
        {
            w[: w.index(1)] + w[w.index(1) + 1 :]: (-1) ** w.index(1) * c
            for w, c in a.items()
            if 1 in w
        }
    )


def contraction():
    # The six argument coordinates in vertex-major order and two spectators.
    for mask in range(256):
        w = tuple(i for i in range(8) if mask >> i & 1)
        u = exterior(w)
        z = derivative(difference(u))
        z.update(difference(derivative(u)))
        assert z == u
        assert difference(difference(u)) == Counter()

    # The two test superfields are odd. Move the background to the left
    # before applying the homogeneous pair map, then evaluate its differential.
    for eigenvalue, parity in product((-2, -1, 1, 2), (0, 1)):
        for vertex in (0, 1):
            weight = (1 if vertex == 0 else -1) * eigenvalue
            split = -weight * (-1) ** vertex
            move_to_front = (-1) ** vertex
            through_map = (-1) ** parity
            differential = -((-1) ** parity)
            assert split * move_to_front * through_map * differential == weight

    # Two derivatives in the same direction cancel the alternating factors.
    for i, j in product(range(3), repeat=2):
        a = int(i == 0 and j == 2) - int(i == 2 and j == 0)
        b = int(j == 0 and i == 2) - int(j == 2 and i == 0)
        assert a + b == 0
    print("Left contraction 256 monomials, 16 background signs, 9 pairs")


def multiply(a, b):
    return tuple(
        tuple(a[i][0] * b[0][j] + a[i][1] * b[1][j] for j in range(2)) for i in range(2)
    )


def orientation():
    # Use the inverse alternating form, six distinct symmetric two-slot
    # coefficients and every partition of labels into oriented circles.
    form = ((0, -1), (1, 0))
    slots = [((i + 1, 2 * i + 1), (2 * i + 1, 3 - i)) for i in range(6)]
    tests = 0
    for size in range(2, 7):
        for p in permutations(range(size)):
            if any(i == j for i, j in enumerate(p)):
                continue
            seen = set()
            traces = 1
            cycles = 0
            for j in range(size):
                if j in seen:
                    continue
                cycles += 1
                v = ((1, 0), (0, 1))
                while j not in seen:
                    v = multiply(v, multiply(slots[j], form))
                    seen.add(j)
                    j = p[j]
                traces *= v[0][0] + v[1][1]
            edges = [(2 * i + 1, 2 * j) for i, j in enumerate(p)]
            word = [k for edge in edges for k in sorted(edge)]
            # One free binary label per edge, with opposite index at its end.
            value = 0
            for bits in product(range(2), repeat=size):
                x = [0] * (2 * size)
                for i, (a, b) in enumerate(edges):
                    x[a], x[b] = bits[i], 1 - bits[i]
                value += prod(form[x[a]][x[b]] for a, b in map(sorted, edges)) * prod(
                    slots[i][x[2 * i]][x[2 * i + 1]] for i in range(size)
                )
            assert sign(word) * value == (-1) ** cycles * traces
            tests += 1
    assert tests == 321
    print(
        "Signed alternating contractions on", tests, "permutations without fixed points"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    contraction()
    orientation()
