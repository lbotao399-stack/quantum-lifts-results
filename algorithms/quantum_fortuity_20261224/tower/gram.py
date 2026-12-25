"""Exact vacuum and first module forms at the first possible new even top."""

from hashlib import sha256
from math import gcd
from flint import fmpq_mat

from affine import addvec, pbw


def primitive(v):
    g = gcd(*v.values())
    return {k: t // g for k, t in v.items()}


def adapted(cols, direction):
    """Pivot monomials on the associated graded for the current-length filtration."""
    pivots = {}

    def order(w):
        return len(w), w if direction > 0 else tuple((-d, -u) for d, u in w)

    for col in cols:
        a = dict(col)
        while a:
            j = max(a, key=order)
            if j not in pivots:
                pivots[j] = primitive(a)
                break
            b = pivots[j]
            r = {k: v * b[j] for k, v in a.items()}
            addvec(r, b.items(), -a[j])
            a = primitive(r) if r else r
    assert len(pivots) == len(cols)
    return pivots


def gram(m, exterior=False):
    """Act with positive modes on actual finite highest vectors in the induced module."""
    words, highest, apply, flip, action, prepend = pbw(m, exterior)
    g = highest()
    expected = 1 if exterior else 10
    assert len(g) == expected
    assert len(words) == (2231 if exterior else {3: 1790, 4: 21578}[m])
    basis = adapted(g, 1)

    def test(col, probe):
        for d, i in probe[:-1]:
            col = apply(col, d, flip[i])
        assert all(len(v) == 1 and v[0][0] == 0 for v in col)
        return col.get(probe[-1:], 0)

    def rational(v):
        return f"{v.numerator}/{v.denominator}"

    all_rows = [[] for _ in basis]
    for side in (1, -1):
        tests = adapted(g, side)
        mat = [[rational(test(x, y)) for y in tests] for x in basis.values()]
        assert len(mat) == len(tests) == expected
        for row, a in zip(all_rows, mat, strict=True):
            row.extend(a)
        rank = fmpq_mat(mat).rank()
        assert rank == (0 if exterior else 7)
        print(
            "SO",
            m + 2,
            "exterior" if exterior else "vacuum",
            "pivots",
            side,
            "rank",
            rank,
            "matrix",
            sha256(repr(mat).encode()).hexdigest(),
        )
    assert fmpq_mat(all_rows).rank() == rank
    action.cache_clear()
    prepend.cache_clear()
    return rank


def check(indices):
    assert gram(4, True) == 0
    for m in (3, 4):
        n = m + 2
        vac = gram(m)
        assert indices[n] - vac == 3
        print(
            "SO",
            n,
            "weight",
            n + 1,
            "full signed count",
            indices[n],
            "vacuum",
            vac,
            "additional",
            indices[n] - vac,
            flush=True,
        )
