"""Certify the ten dual rows over Q in the original two Cartan coordinates."""

from functools import cache
from math import comb, prod
import numpy as np
from flint import fmpq_mat, fmpz_mat
from cartan import (
    D,
    act,
    charge,
    generators,
    lists,
    multiply,
    order,
    pair,
    plus,
    rows,
    symmetric,
)


@cache
def rotate(n):
    # Row i gives (-t-a)^(n-i) (3t-a)^i in the original basis.
    powers = np.zeros((n + 1, n + 1), dtype=object)
    for i in range(n + 1):
        for u in range(i + 1):
            for v in range(n - i + 1):
                powers[i, u + v] += (
                    (-1) ** (n - i + u) * 3 ** (i - u) * comb(i, u) * comb(n - i, v)
                )
    return powers


def invariant_test(data, dims, values, width=10):
    # Use actual integer arithmetic, including the determinant of each doubled
    # odd letter, which is one. Both rotations agree on the reflected rows.
    v = np.zeros((dims[0] + 1, prod(i + 1 for i in dims[1:]), width), dtype=object)
    needed = []
    for k, sign, i, j in data:
        if k in values:
            v[i, j] = sign * 3 ** (len(k[1]) // 2) * values[k].astype(object)
        needed.append((i, j))
    tmp = v.reshape(tuple(i + 1 for i in dims) + (width,))
    for axis, n in enumerate(dims):
        x = np.moveaxis(tmp, axis, 0)
        y = rotate(n) @ x.reshape(n + 1, -1)
        tmp = np.moveaxis(y.reshape(x.shape), 0, axis)
    i, j = np.asarray(needed).T
    assert not (tmp.reshape(v.shape)[i, j] * 2 + 2 ** sum(dims) * v[i, j]).any()


def exact(B, values):
    # Each stored value is the integer 3^(B+1-|simple|/2) times the
    # proposed covector. A chosen product preserves the simple length.
    zero = np.zeros(10, dtype=np.int64)
    maxabs = max(int(np.max(np.abs(x))) for x in values.values())
    assert maxabs < 10000
    seen = paired = omitted = rotations = 0
    for w in lists(B):
        if order(w)[0] < B + 2:
            continue
        data, dims = rows(w)
        active = False
        for k, sign, i, j in data:
            c, s = k
            active |= k in values
            seen += int(k in values)
            if symmetric(k):
                omitted += 1
                assert k not in values
            p = pair(s)
            if not p:
                continue
            paired += 1
            if len(p) == 1:
                assert k not in values
                continue
            assert sum(map(abs, p.values())) * maxabs < 2**62
            q = sum(
                (n * values[c, t] for t, n in p.items() if (c, t) in values), start=zero
            )
            assert not q.any()
        if active:
            rotations += 1
            invariant_test(data, dims, values)
    assert seen == len(values)
    print(
        "B, nonzero rows, maximum integer, products, symmetric rows, active rotations:",
        B,
        seen,
        maxabs,
        paired,
        omitted,
        rotations,
        flush=True,
    )


def evaluate(poly, B, values):
    ans = [0] * 10
    for (c, s), n in poly.items():
        w = tuple(sorted(c + s))
        assert charge(w) == (3 * B - 5, B - 1, B - 1, 1, 1) and len(w) == 3 * B - 2
        assert order(w)[0] >= B + 2 and len(s) % 2 == 0
        if (c, s) in values:
            for j, v in enumerate(values[c, s]):
                ans[j] += n * 3 ** (len(s) // 2) * int(v)
    return ans


def matrices(B, values):
    A = []
    R = []
    for a, b, P in generators():
        X = act(P, a, b)
        if B == 8:
            A.append(evaluate(X, B, values))
            continue
        Y = multiply(D, X)
        Z = multiply(act(D, a, b), P)
        assert act(multiply(D, P), a, b) == plus(Y, Z)
        A.append(evaluate(Y, B, values))
        R.append(evaluate(Z, B, values))
    A = fmpq_mat(fmpz_mat(A)) / 3 ** (B + 1)
    print("B, exact test determinant:", B, A.det(), flush=True)
    assert A.det() != 0
    if B == 8:
        return A
    R = fmpq_mat(fmpz_mat(R)) / 3 ** (B + 1)
    # Degree at most ten. Check at eleven integer arguments.
    for r in range(11):
        assert 210 * (A + r * R).det() == (r + 5) * (r + 6) * (r + 7) * A.det()
    print("Transport determinant ratio: (r+5)(r+6)(r+7)/210.")
    return A
