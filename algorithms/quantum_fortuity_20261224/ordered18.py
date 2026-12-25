"""Ordered maps at level 18, including direct second action and variation of colour."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import lcm

from fermat import tree, loop
from leigh import deg
from traces18 import WIDTH, Row, shift, integral, eliminate, rank, echelon, modulo

row = cache(Row)


def spaces(sign, phase, grade):
    return [
        (row(sign, phase, p, grade - p), row(sign, phase, p, grade + 1 - p))
        for p in range(4)
    ]


def matrices(rows, n=4, *, classical=False):
    out = []
    for p, (u, v) in enumerate(rows):
        cols = []
        for k in u.v:
            if u.weight[0] + 3 * p == 9 and len(sum(k, ())) + p >= 7:
                # No direct two-loop term on these sources.
                assert (
                    sum(sorted((deg[i] for t in k for i, a, b in t), reverse=True)[:3])
                    <= 5
                )
            a = v.proj(tree(k, n))
            b = rows[p + 1][1].proj(loop(k, n)) if p < 3 and not classical else {}
            cols.append((a, b))
        out.append(cols)
    return out


def stacked(rows, matrix, lo=0, hi=3, finite=False, *, carry=None, second=None):
    """Rank and coefficients of kernel vectors, optionally only in row zero."""
    pivots = {}
    removed = 0
    ker = []
    for p in range(hi, lo - 1, -1):
        constraints = rows[p][1].constraints(finite)
        for a in constraints:
            assert eliminate(pivots, shift(a, p)) is None
        removed += len(constraints)
        cols = sorted(
            enumerate(matrix[p]),
            key=lambda pair: (len(pair[1][0]), len(pair[1][1]), pair[0]),
        )
        for i, (a, b) in cols:
            d = shift(a, p)
            if p < hi:
                d.update(shift(b, p + 1))
            if second is not None and p == 0 and hi >= 2:
                d.update(shift(second[i], 2))
            track = {}
            if carry == "all" or (carry == "top" and not p):
                track[WIDTH * p + i] = lcm(*(x.denominator for x in d.values()))
            dep = eliminate(pivots, integral(d), track)
            if dep:
                ker.append(dep)
    return len(pivots) - removed, ker, pivots


def interval(rows, matrix, lo, hi, finite):
    return stacked(rows, matrix, lo, hi, finite)[0]


def diagonal(rows, matrix, finite):
    return [interval(rows, matrix, p, p, finite) for p in range(4)]


def first(rows, matrix, finite):
    r = diagonal(rows, matrix, finite)
    d = [interval(rows, matrix, p, p + 1, finite) - r[p] - r[p + 1] for p in range(3)]
    assert min(d) >= 0
    return r, d


def apply(cols, v, r):
    out = Counter()
    for j, x in v.items():
        for k, c in cols[j][r].items():
            out[k] += x * c
    return {k: x for k, x in out.items() if x}


def opposite(pivots, z):
    """Find a preimage of -z. A sentinel records the changing integer scale."""
    t = eliminate(pivots, integral(z), {-1: lcm(*(x.denominator for x in z.values()))})
    assert t is not None
    n = t.pop(-1)
    return {i: Fraction(x, n) for i, x in t.items()}


def incoming(rows, matrix, upper, following):
    """Six-letter sources. Q_2 lands in the two second-ghost jets and Q_0 is injective there."""
    w, v = upper[2]
    assert rows[2][1] is w and rows[1][1] is upper[1][0]
    allowed = [
        i
        for i, t in enumerate(w.v)
        if all(
            (k <= 2 and not p + m) or (k == 7 and p == m == 1)
            for word in t
            for k, p, m in word
        )
    ]
    size = rank(w.spin + [{i: 1} for i in allowed]) - len(w.spin)
    pivots = echelon(v.spin)
    for i in allowed:
        col = following[2][i][0]
        f = lcm(*(x.denominator for x in col.values()))
        eliminate(pivots, integral(col), {i: f})
    assert len(pivots) - len(v.spin) == size
    second = []
    split = []
    constraints = echelon(v.spin)
    for _, b in matrix[0]:
        square = apply(following[1], b, 1)
        t = opposite(pivots, square)
        q = apply(following[2], t, 0)
        z = Counter(square)
        z.update(q)
        assert not modulo(constraints, [integral(z)])
        second.append(t)
        split.append(integral(q))
    assert rank(split + v.spin) - len(v.spin) == size
    finite_rank = rank(split + v.constraints(True)) - len(v.constraints(True))

    result = []
    for finite in (False, True):
        r, d = first(rows, matrix, finite)
        u = upper[3][0]
        # No second or later incoming image into row three.
        assert (u.fin if finite else u.n) - r[3] - interval(
            upper, following, 3, 3, finite
        ) == 0
        full = stacked(rows, matrix, 0, 2, finite, second=second)[0] + r[3]
        assert full == sum(r) + sum(d)
        result.append(full)
    return result, (size, finite_rank)


def colour_column(rows, matrix, p, i, n, cap):
    u = rows[p][0].v[i]
    out = {}
    for j, terms in enumerate(matrix[p][i]):
        if p + j > cap:
            break
        for k, x in terms.items():
            v = rows[p + j][1].v[k]
            out[WIDTH * (p + j) + k] = Fraction(n, 4) ** (len(v) - len(u) - j) * x
    return out


def difference(x, y):
    d = Counter(x)
    d.subtract(y)
    return {i: t for i, t in d.items() if t}


def variation(rows, matrix):
    """In the basis with the trace powers included, the pencil is affine in 1/N^2."""
    other = matrices(rows, 8)
    check = matrices(rows, 5)
    change = {}
    for p, (source, _) in enumerate(rows):
        for i in range(len(source.v)):
            d = colour_column(rows, matrix, p, i, 4, 3)
            b = difference(colour_column(rows, other, p, i, 8, 3), d)
            assert all(k >= WIDTH * (p + 1) for k in b)
            assert difference(colour_column(rows, check, p, i, 5, 3), d) == {
                k: Fraction(12, 25) * x for k, x in b.items()
            }
            change[WIDTH * p + i] = b
    return change


def regular(change, cap, kernel, pivots):
    """Check that every kernel vector extends by a correction linear in the pencil parameter."""

    def delta(u):
        v = Counter()
        for i, x in u.items():
            if i // WIDTH == cap:
                continue
            for j, t in change[i].items():
                v[j] += x * t
        return integral(v)

    images = {}
    corrections = []
    for u in kernel:
        z = delta(u)
        if z and eliminate(images, z) is None:
            corrections.append(opposite(pivots, z))
    for v in corrections:
        assert not eliminate(images, delta(v), insert=False)
    return len(images)


def obstruction(matrix, p, v):
    z = Counter()
    for j in (0, 1):
        z.update(shift(apply(matrix[p], v, j), p + j))
    return integral(z)
