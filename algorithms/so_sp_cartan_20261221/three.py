"""Fundamental tensor integration at degree twelve on SO(2n+1) and USp(2n)."""

from functools import cache
from itertools import product
from fractions import Fraction as Q
from collections import Counter


def pairings(a):
    if not a:
        yield ()
    else:
        for i in range(1, len(a)):
            for p in pairings(a[1:i] + a[i + 1 :]):
                yield ((a[0], a[i]),) + p


def cycles(p, q):
    a = dict(p)
    a.update((k, i) for i, k in p)
    b = dict(q)
    b.update((k, i) for i, k in q)
    sizes = []
    while a:
        i = j = next(iter(a))
        h = 0
        while True:
            k = a.pop(i)
            del a[k]
            i = b[k]
            h += 1
            if i == j:
                break
        sizes.append(h)
    return tuple(sorted(sizes))


@cache
def scheme(m):
    p = tuple(pairings(tuple(range(2 * m))))
    ref = p[0]
    ring = [cycles(ref, a) for a in p]
    types = list(dict.fromkeys(ring))
    data = []
    for t in types:
        base = p[ring.index(t)]
        data.append(Counter((lab, len(cycles(base, v))) for v, lab in zip(p, ring)))
    return types, data


def solve(rows):
    """An exact solution with unused coordinates set to zero."""
    A = [list(map(Q, r)) for r in rows]
    pivot = []
    for j in range(len(rows)):
        k = len(pivot)
        p = next((i for i in range(k, len(A)) if A[i][j]), None)
        if p is None:
            continue
        A[p], A[k] = A[k], A[p]
        pivot.append(j)
        A[k] = [x / A[k][j] for x in A[k]]
        for i in range(len(A)):
            if i != k:
                A[i] = [x - A[i][j] * y for x, y in zip(A[i], A[k])]
    x = [Q(0)] * len(rows)
    for i, j in enumerate(pivot):
        x[j] = A[i][-1]
    assert all(sum(a * b for a, b in zip(r, x)) == r[-1] for r in rows)
    return x, len(pivot)


@cache
def weights(n, group, m):
    labels, data = scheme(m)
    N = 2 * n + 1 if group == "B" else -2 * n
    sign = 1 if group == "B" else (-1) ** m
    M = [
        [sum(sign * d[label, k] * N**k for k in range(1, m + 1)) for label in labels]
        for d in data
    ]
    rows = [[sum(u * v for u, v in zip(a, b)) for b in zip(*M)] + [a[0]] for a in M]
    v, rank = solve(rows)
    return dict(zip(labels, v)), rank


def tensors(labels, group, columns):
    # The second fundamental index in each block is fixed by the first.
    blocks = []
    for label in sorted(set(labels)):
        pos = tuple(
            k for j, z in enumerate(labels) if label == z for k in (2 * j, 2 * j + 1)
        )
        blocks.append(list(pairings(pos)))
    out = Counter()
    for family in product(*blocks):
        p = tuple(sorted(sum(family, ())))
        a = sum(p, ())
        parity = sum(u > v for j, u in enumerate(a) for v in a[j + 1 :])
        for bits in (
            product((0, 1), repeat=len(labels)) if columns else [(0,) * len(labels)]
        ):
            s = tuple(j % 2 ^ bits[j // 2] for j in range(2 * len(labels)))
            if group == "B":
                if all(s[i] == s[k] for i, k in p):
                    out[p] += (-1) ** sum(bits)
            else:
                if all(s[i] != s[k] for i, k in p):
                    out[p] += (-1) ** (parity + sum(s[i] for i, k in p))
    return {p: v for p, v in out.items() if v}


def integrate(n, group, row, col):
    assert len(row) == len(col) and max(row + col) <= n
    w, _ = weights(n, group, len(row))
    R, C = tensors(row, group, False), tensors(col, group, True)
    return sum(v * z * w[cycles(p, q)] for p, v in R.items() for q, z in C.items())


def compare():
    columns = (1, 1, 2, 2, 3, 3)
    cases = [columns, (1, 1, 2, 3, 2, 3), (1, 2, 2, 3, 3, 1)]
    for n in [3, 4, 5, 6, 7]:
        print("Haar ranks", n, *(weights(n, g, 6)[1] for g in "BC"))
        for row in cases:
            b, c = (integrate(n, g, row, columns) for g in "BC")
            print(n, "".join(map(str, row)), b, c, b - c)


if __name__ == "__main__":
    compare()
