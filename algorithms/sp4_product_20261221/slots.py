"""Divided native Taylor letters. The low three bits record theta membership."""

from functools import cache


def coding(x):
    a, b, s = x
    return (a * 5 + b) * 8 + sum(1 << i for i in s)


def decode(x):
    d, m = divmod(x, 8)
    return (*divmod(d, 5), tuple(i for i in range(3) if (m >> i) & 1))


O = [(1 + (i % 8).bit_count()) % 2 for i in range(200)]


def sg(k):
    return 1 - 2 * (k % 2)


@cache
def change(l, i, j):
    a, b, s = decode(l)
    if i >= 3:
        x = [a, b]
        if not x[j - 3]:
            return 0, l
        x[j - 3] -= 1
        x[i - 3] += 1
        return x[i - 3], coding((*x, s))
    if j not in s or i in s:
        return 0, l
    return sg(s.index(j) + sum(k < i for k in s if k != j)), l ^ (1 << i) ^ (1 << j)
