"""Triangular solves and exact checks on a subset of the output coordinates."""

from collections import Counter
from heapq import heapify, heappop, heappush
from math import gcd, lcm
from random import Random

from flint import fmpq, fmpq_mat

from couplings import add
from traces18 import eliminate, integral, primitive


def combination(columns, coeff):
    out = {}
    for i, c in coeff.items():
        add(out, c, columns[i])
    return out


def clear_denominators(v):
    factor = lcm(*(int(x.denominator) for x in v.values() if not isinstance(x, int)))
    return {k: int(x * factor) for k, x in v.items() if x}, factor


def adjust(a, b, u, v):
    if u != 1:
        a = {j: c * u for j, c in a.items()}
    return add(a, v, b)


def insert(pivots, order, column, witness):
    """Fraction-free column operations, always removing the earliest coordinate."""
    a, b = column.copy(), witness
    while a:
        i = min(a, key=order.__getitem__)
        if i not in pivots:
            d = gcd(*a.values(), *b.values())
            if a[i] < 0:
                d = -d
            if d != 1:
                a = {j: x // d for j, x in a.items()}
                b = {j: x // d for j, x in b.items()}
            pivots[i] = order[i], a, b
            return None
        _, r, s = pivots[i]
        d = gcd(a[i], r[i])
        u, v = r[i] // d, -a[i] // d
        a = adjust(a, r, u, v)
        if b:
            b = adjust(b, s, u, v)
    return b


def tree_pivots(rows, names, witnesses):
    """The split preserves trace count or raises it. Prioritize fewer traces."""
    freq = Counter(k for a, _ in rows for k in a)
    ordered = sorted((len(w), freq[i], i) for w, i in names.items())
    order = {k: pos for pos, (_, _, k) in enumerate(ordered)}
    seq = sorted(
        range(len(rows)),
        key=lambda j: (len(rows[j][0]), sum(freq[k] for k in rows[j][0])),
    )
    pivots, kernel = {}, []
    for j in seq:
        col, d = rows[j]
        y = insert(pivots, order, col, {j: d} if witnesses else {})
        if y:
            kernel.append(y)
    if witnesses:
        assert len(rows) == len(pivots) + len(kernel)
    return pivots, kernel


def reduce_column(pivots, column, *, witness=False):
    """Return a residual and, if requested, a primitive of the subtracted part.

    A triangular rule may introduce only later pivot coordinates. The heap
    visits each affected pivot once. No dense adjugate is needed.
    """
    v, pre = column.copy(), {}
    keys = [(pivots[k][0], k) for k in v if k in pivots]
    heapify(keys)
    while keys:
        _, i = heappop(keys)
        x = v.pop(i)
        if not x:
            continue
        _, row, b = pivots[i]
        if row[i] != 1:
            if isinstance(x, int) and x % row[i] == 0:
                x //= row[i]
            else:
                x = fmpq(x) / row[i]
        for k, y in row.items():
            if k == i:
                continue
            if k in v:
                v[k] -= x * y
            else:
                v[k] = -x * y
                if k in pivots:
                    heappush(keys, (pivots[k][0], k))
        if witness:
            add(pre, x, b)
    return {k: x for k, x in v.items() if x}, pre


def kernel(columns):
    """Rational kernel with verification against *all* sparse coordinates.

    Project just to propose dependencies. The pivot columns are independent
    on the projection. If all complementary columns have true relations,
    this is also an upper bound on rank. Otherwise add separating rows.
    """
    count = len(columns)
    keys = sorted({k for v in columns for k in v})
    if not keys:
        return [{j: 1} for j in range(count)]
    Random(773).shuffle(keys)
    choice = keys[: 2 * count]
    while True:
        matrix = fmpq_mat(len(choice), count)
        for i, k in enumerate(choice):
            for j, col in enumerate(columns):
                if k in col:
                    matrix[i, j] = col[k]
        r, rank = matrix.rref()
        piv = [next(j for j in range(count) if r[i, j]) for i in range(rank)]
        assert all(r[i, j] == 1 for i, j in enumerate(piv))
        nonpiv = sorted(set(range(count)) - set(piv))
        out, more = [], set()
        for k in nonpiv:
            row = {j: -r[i, k] for i, j in enumerate(piv) if r[i, k]}
            row[k] = 1
            y = primitive(integral(row))
            z = combination(columns, y)
            if z:
                assert not set(z).intersection(choice)
                more.update(list(z)[:3])
            out.append(y)
        if not more:
            assert len(out) + rank == count
            return out
        choice.extend(sorted(more))


def rank(columns):
    return len(columns) - len(kernel(columns))


def independent(columns):
    pivots = {}
    return [i for i, z in enumerate(columns) if eliminate(pivots, integral(z)) is None]
