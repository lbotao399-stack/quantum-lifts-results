"""Tests using negative and positive meson modes and odd Taylor coefficients."""

from itertools import permutations, product
from math import prod
from collections import Counter


def probes(n):
    m = n - 2
    partitions = [(3,), (2, 1), (1, 1, 1)]
    gram = []
    for p in partitions:
        b = p + (0,) * (m - len(p))
        terms = Counter()
        for w in permutations(range(m)):
            left = set(range(m))
            cycles = 0
            while left:
                cycles += 1
                i = next(iter(left))
                while i in left:
                    left.remove(i)
                    i = w[i]
            for r in product(*(range(i + 1) for i in b)):
                t = [r[i] + b[j] - r[j] for i, j in enumerate(w)]
                d = tuple(sorted(filter(None, t), reverse=True))
                assert sum(d) == 3
                terms[d] += 2**m * (-1) ** (m - cycles) * n**cycles
        row = [terms[k] for k in partitions]
        # Setting all Taylor parameters of degree i to z^i gives the total derivative.
        assert sum(row) == prod(i + 1 for i in p) * 2**m * prod(range(3, n + 1))
        gram.append(row)
    det = sum(
        (-1) ** sum(i > j for a, i in enumerate(w) for j in w[a + 1 :])
        * prod(gram[i][j] for i, j in enumerate(w))
        for w in permutations(range(3))
    )
    scale = 2**m * prod(range(3, n + 1))
    assert [[3 * x for x in row] for row in gram] == [
        [scale * x for x in row]
        for row in (
            (2 * (n + 3), -2 * (n - 3), 0),
            (-2, 2 * (n + 6), -2 * (n - 4)),
            (0, -12, 36),
        )
    ]
    assert 9 * det == 16 * scale**3 * (n + 5) * (2 * n + 15) != 0
    print("SO", n, "meson probes", gram, "determinant", det)


def exterior(p):
    # Coefficient at z^(2p) in (partial B)(z) B(z) against the occupied orders p-1 through 0.
    c = Counter()
    for i in range(1, 2 * p + 2):
        j = 2 * p + 1 - i
        if i < p or j < p or i == j:
            continue
        c[tuple(sorted((i, j), reverse=True))] += i * (1 if i > j else -1)
    assert c == {(p + 1, p): 1}


def check():
    for n in (5, 6, 7, 8):
        probes(n)
    for p in range(101):
        exterior(p)
    print(
        "First Taylor coefficient for each occupied block from 0 through 100 equals one."
    )


if __name__ == "__main__":
    check()
