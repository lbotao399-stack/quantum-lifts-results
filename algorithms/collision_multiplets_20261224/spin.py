"""Two spin counts, large-level inequalities and the four residue constructions."""

from collections import Counter
from functools import cache
from math import comb, prod


def convolve(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def char_by_slots(n):
    # n slots with repetition in the binary form of degree n.
    ways = [[0] * (n * n + 1) for _ in range(n + 1)]
    ways[0][0] = 1
    for i in range(n + 1):
        for k in range(1, n + 1):
            for t in range(i, k * i + 1):
                ways[k][t] += ways[k - 1][t - i]
    return ways[-1]


@cache
def partitions_inside(a, b):
    # Split by whether the diagram fills its first row.
    if not a or not b:
        return (1,)
    x = partitions_inside(a, b - 1)
    y = partitions_inside(a - 1, b)
    ans = [0] * (a * b + 1)
    for i, v in enumerate(x):
        ans[i] += v
    for j, v in enumerate(y):
        ans[b + j] += v
    return tuple(ans)


def irreps(chi):
    n = len(chi) - 1
    return Counter(
        {n - 2 * i: chi[i] - (chi[i - 1] if i else 0) for i in range(1 + n // 2)}
    )


def tensor(a, b):
    c = Counter()
    for i, x in a.items():
        for j, y in b.items():
            if x and y:
                for k in range(abs(i - j), i + j + 1, 2):
                    c[k] += x * y
    return c


def jet_cost(L):
    s = L * (L + 3) // 2
    d = L * (2 * L * L + 9 * L + 13) // 6
    assert s == sum(range(2, L + 2))
    assert d == sum(i * i for i in range(2, L + 2))
    assert 8 * s + 6 * d == L * (2 * L * L + 13 * L + 25)
    return s, d, 8 * s + 6 * d


def family():
    base = [1]
    allspin = Counter({0: 1})
    for L in range(1, 9):
        n = L + 1
        s, d, cost = jet_cost(L)
        seq = char_by_slots(n)
        other = partitions_inside(n, n)
        assert tuple(seq) == other and sum(seq) == comb(2 * n, n)
        assert seq == seq[::-1]
        base = convolve(base, seq)
        allspin = tensor(allspin, irreps(other))
        assert allspin == irreps(base)
        assert min(allspin.values()) >= 0
        dim = prod(comb(2 * i, i) for i in range(2, L + 2))
        assert len(base) == d + 1 and sum(base) == dim
        assert sum((h + 1) * x for h, x in allspin.items()) == dim
        square = convolve(base, base)
        diag = sum(x * x for x in allspin.values())
        pos = sum(x * x for h, x in allspin.items() if h >= 4)
        assert (d + 1) ** 3 * pos >= (dim // 6) ** 2
        assert diag == square[d] - square[d - 1]
        assert diag >= 2 ** (L * L)
        if L == 1:
            assert diag == 2
        four = []
        for r, (copies, order, offset) in enumerate(
            ((0, 0, 0), (3, 3, 21), (2, 2, 14), (1, 1, 7))
        ):
            assert offset == 4 * copies + 3 * order and offset % 4 == r
            target = order % 2
            # Compare the adjacent-weight subtraction with a count using
            # tensor product intervals, independent of magnetic coefficients.
            full = convolve(square, [1] * (order + 1))
            mid = (len(full) - 1 - target) // 2
            rank = full[mid] - full[mid - 1]
            direct = 0
            for h in range(abs(order - target), order + target + 1, 2):
                direct += sum(
                    x * allspin[j]
                    for i, x in allspin.items()
                    for j in range(abs(i - h), i + h + 1, 2)
                )
            assert rank == direct and rank >= pos
            if r == 0:
                assert rank == diag
            four.append(rank)
            for extra in (0, 1, 3):
                charges = (
                    21,
                    8 + 2 * (s + extra + copies),
                    8 + 2 * s,
                    d + (order + 1) // 2,
                    d + order // 2,
                )
                assert (
                    2 * sum(charges[:3]) + 3 * sum(charges[3:])
                    == 74 + cost + offset + 4 * extra
                )
        if L <= 5:
            print(
                "L,s,D,SU(3) base level, W dimension, four counts:",
                L,
                s,
                d,
                74 + cost,
                dim,
                four,
            )
    print("Spin character methods agree through L=8.")


def run():
    family()
    for L in range(1, 50):
        s, d, cost = jet_cost(L)
        for i in range(2, L + 2):
            assert (2 * i + 1) * comb(2 * i, i) >= 2 ** (2 * i)
        edge = jet_cost(L + 1)[2] + 21
        for n in range(cost + 21, edge):
            offset = [0, 21, 14, 7][(n - cost) % 4]
            assert (n - cost - offset) % 4 == 0 and n >= cost + offset
    print("No gaps in the four degree progressions through L=49.")


if __name__ == "__main__":
    run()
