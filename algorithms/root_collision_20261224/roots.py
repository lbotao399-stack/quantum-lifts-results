"""Weyl orbits, adjoint pole orders and finite checks on the signed groups."""

from collections import Counter
from itertools import combinations, product
from math import comb, factorial, prod
from fractions import Fraction


def cartan(family, r):
    a = [[2 * int(i == j) for j in range(r)] for i in range(r)]

    def link(i, j):
        a[i][j] = a[j][i] = -1

    if family == "E":
        for i in range(r - 2):
            link(i, i + 1)
        link(2, r - 1)
    elif family == "D":
        for i in range(r - 2):
            link(i, i + 1)
        link(r - 3, r - 1)
    else:
        for i in range(r - 1):
            link(i, i + 1)
    if family == "B":
        a[-1][-2] = -2
    if family == "C":
        a[-2][-1] = -2
    if family == "F":
        a[2][1] = -2
    if family == "G":
        a[0][1] = -3
    return a


def orbits(a):
    r = len(a)

    def reflect(v, i):
        t = sum(x * y for x, y in zip(v, a[i], strict=True))
        return v[:i] + (v[i] - t,) + v[i + 1 :]

    def closure(seed):
        pending = [seed]
        seen = {seed}
        while pending:
            v = pending.pop()
            for i in range(r):
                w = reflect(v, i)
                if w not in seen:
                    seen.add(w)
                    pending.append(w)
        return seen

    remaining = {tuple(int(i == j) for j in range(r)) for i in range(r)}
    groups = []
    while remaining:
        o = closure(min(remaining))
        remaining -= o
        groups.append(o)
    positives = {v for o in groups for v in o if min(v) >= 0}
    assert sum(len(o) for o in groups) == 2 * len(positives)
    for i in range(r):
        e = tuple(int(j == i) for j in range(r))
        assert {reflect(v, i) for v in positives - {e}} == positives - {e}
    return groups


def check_family(family, r):
    a = cartan(family, r)
    groups = orbits(a)
    lengths = sorted(len(o) // 2 for o in groups)
    expected = {
        "A": [r * (r + 1) // 2],
        "B": [r, r * (r - 1)],
        "C": [r, r * (r - 1)],
        "D": [r * (r - 1)],
        "E": [{6: 36, 7: 63, 8: 120}.get(r, 0)],
        "F": [12, 12],
        "G": [3, 3],
    }
    assert lengths == expected[family]
    coroots = [
        Counter(sum(x * y for x, y in zip(v, row)) for o in groups for v in o)
        for row in a
    ]
    if family in "ADE":
        assert all(max(c) == 2 and c[2] == 1 for c in coroots)
        pole0, pole1, e = 8, 11, 36
    elif family in "BCF":
        assert all(max(c) == 2 for c in coroots)
        pole0, pole1, e = 12, 16, 46
    else:
        assert max(max(c) for c in coroots) == 3
        pole0, pole1, e = 18, 24, 60
    assert e % 2 == 0 and 1 <= e - 6 - pole0 - 10 - pole1 <= 2
    n = sum(lengths)
    return [e * (n - 1) + 4 * (b - 1) for b in lengths]


def flats(r):
    # Exhaust the equations x_i=0 or x_i=+-x_j. A flat is recorded by all its walls.
    walls = [(i,) for i in range(r)] + [
        (i, j, s) for i, j in combinations(range(r), 2) for s in (-1, 1)
    ]
    seen = set()
    types = Counter()
    for pair in combinations(walls, 2):
        lines = [{(j, 1)} for j in range(r)]
        zero = set()
        for eq in pair:
            if len(eq) == 1:
                zero.add(eq[0])
            else:
                i, j, s = eq
                lines[i].add((j, s))
                lines[j].add((i, s))
        for i in range(r):
            todo = list(lines[i])
            while todo:
                j, s = todo.pop()
                for k, t in list(lines[j]):
                    if (k, s * t) not in lines[i]:
                        lines[i].add((k, s * t))
                        todo.append((k, s * t))
            if (i, -1) in lines[i]:
                zero.add(i)
        zero = {i for i in range(r) if any(j in zero for j, s in lines[i])}
        flat = tuple((i,) for i in sorted(zero)) + tuple(
            (i, j, s)
            for i, j, s in walls[r:]
            if (i in zero and j in zero) or (j, s) in lines[i]
        )
        if flat in seen:
            continue
        seen.add(flat)
        types[len(zero), len(flat)] += 1
    # Two zero pairs, one zero and one equal pair, a triple, or two disjoint pairs.
    assert types == Counter(
        {
            (2, 4): comb(r, 2),
            (1, 2): 2 * r * comb(r - 1, 2),
            (0, 3): 4 * comb(r, 3),
            (0, 2): 12 * comb(r, 4),
        }
    )
    assert sum(comb(n, 2) * c for (_, n), c in types.items()) == comb(r * r, 2)
    return len(seen)


def signed_check():
    # Restriction of the two local arrangements at the exceptional rank-two isomorphism.
    for u, v in product(range(-4, 5), repeat=2):
        x, y = u + v, u - v
        assert (x * x + y * y, x * x * y * y) == (
            2 * (u * u + v * v),
            (u * u - v * v) ** 2,
        )
        assert (x * x - y * y) ** 2 == 16 * u * u * v * v
        assert (-x, -y) == (-u - v, -u + v)
    sums = 0
    for r in range(3, 10):
        n = flats(r)
        sums += n
        assert check_family("B", r) == check_family("C", r)
        axis, pair = check_family("B", r)
        assert (axis, pair) == (
            46 * (r * r - 1) + 4 * (r - 1),
            46 * (r * r - 1) + 4 * (r * (r - 1) - 1),
        )
        print(
            "rank, distinct codimension-two flats, two polynomial shifts:",
            r,
            n,
            axis,
            pair,
        )
        # The residue of the two normalized series in degree d.
        normal = Fraction(1, prod(range(1, r))) + Fraction(1, prod(range(1, r - 1)))
        hypersurface = Fraction(
            2 * r * r, prod(2 * j for j in range(1, r + 1))
        ) * 2 ** (r - 1)
        assert normal == hypersurface == Fraction(r, factorial(r - 1))
        for d in range(25):

            def partitions(parts):
                seq = [1] + [0] * d
                for a in parts:
                    for j in range(a, d + 1):
                        seq[j] += seq[j - a]
                return seq

            x = partitions(range(1, r))
            y = partitions([1] + list(range(1, r - 1)))
            assert y[-1] == sum(partitions(range(1, r - 1)))
            if r == 3:
                assert x[-1] + y[-1] == d + d // 2 + 2
    print("distinct rank-two flats checked:", sums)


def run():
    samples = [(f, r) for f in "ABCD" for r in range(4 if f == "D" else 2, 13)]
    samples.extend([("E", 6), ("E", 7), ("E", 8), ("F", 4), ("G", 2)])
    for f, r in samples:
        shifts = check_family(f, r)
        if f in "EFG":
            print("type and general shifts:", f, r, shifts)
    print("root systems checked:", len(samples))
    signed_check()


if __name__ == "__main__":
    run()
