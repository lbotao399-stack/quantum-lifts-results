"""Exact checks of the three-colour diagonal quotient at its limiting degrees."""

from collections import Counter
from functools import cache, lru_cache
from itertools import product
from math import comb

import numpy as np
from flint import fmpz_mat, fmpz, nmod_mat

PRIME = 1000003


def words(u, h):
    """Residual species, with bits 1,2,3 and divided orders +,-."""
    alphabet = [
        (i, j, k, p, q)
        for i, j, k, p, q in product(
            range(2), range(2), range(2), range(u + 1), range(u + 1)
        )
        if j + k + p + q
    ]

    def rec(w, b, c, plus, minus, left, idx):
        if not (b + c + plus + minus + left):
            yield w
            return
        for pos in range(idx, len(alphabet)):
            slot = alphabet[pos]
            i, j, k, p, q = slot
            dest = b - j, c - k, plus - p, minus - q, left - 1 + i
            if min(dest) < 0:
                continue
            if (i + j + k) % 2 == 0 and w[-2:] == (slot, slot):
                continue
            yield from rec(w + (slot,), *dest, pos)

    yield from rec((), 8 - u, 8 - u, u, u, h, 0)


@cache
def coefficient(n, x, y):
    # [z^y] (1+z)^(n-x) (1-z)^x
    return sum(
        (-1) ** j * comb(n - x, y - j) * comb(x, j)
        for j in range(max(0, y - n + x), min(x, y) + 1)
    )


def tensor(dims, x, y):
    value = 1
    for n, i, j in zip(dims, x, y, strict=True):
        value *= coefficient(n, i, j)
    return value


def weights(dims):
    return list(product(*(range(r + 1) for r in dims)))


@cache
def easy(n, b, det, Y):
    """Polarize the b singletons separately and pair them among themselves."""
    D = Y - n
    for i in range(b // 2 + 1):
        for j in range(det, (n - b) // 2 + 1):
            if Y >= 3 * n - i - j - 4 and D >= n - 2 * (i + j):
                continue
            dims = (D, b - 2 * i, n - b - 2 * j)
            args = weights(dims)
            cols = [
                x
                for x in args
                if (2 * sum(x) - sum(dims)) % 3 == 0
                and x <= tuple(a - z for a, z in zip(dims, x))
            ]
            rows = [
                (d, v, w)
                for d, v, w in args
                if (d + v + w + i + j) % 2 == 0 and d < w + j + (v + i) % 2
            ]
            if not rows:
                continue
            matrix = nmod_mat([[tensor(dims, x, y) for x in cols] for y in rows], PRIME)
            if matrix.rank() != len(rows):
                return False
    return True


def label(slot):
    return (
        "".join(str(i + 1) for i, x in enumerate(slot[:3]) if x)
        + "+" * slot[3]
        + "-" * slot[4]
    )


SINGLETONS = ("2", "3", "+", "-")


@cache
def pairs(v, extra):
    """Maximum number of disjoint permitted traceless pairs, without scalar powers."""
    best = 0
    for x in set(v):
        rest = list(v)
        rest.remove(x)
        for y in set(rest):
            if (
                (x in SINGLETONS and y in SINGLETONS)
                or (x in ("2", "3") and y in ("1" + x, "23", "123"))
                or (x in ("+", "-") and y in ("12", "13"))
                or (
                    extra
                    and x in ("2+", "3+", "2-", "3-")
                    and y in ("1+", "1-", "2+", "2-", "3+", "3-")
                    and x[-1] != y[-1]
                )
            ):
                step = rest.copy()
                step.remove(y)
                best = max(best, 1 + pairs(tuple(step), extra))
    return best


@lru_cache(maxsize=3)
def transform(dims):
    vals = weights(dims)
    coeffs = np.ones((len(vals), len(vals)), dtype=np.int64)
    for j, n in enumerate(dims):
        a = np.array(
            [[coefficient(n, x, y) for x in range(n + 1)] for y in range(n + 1)],
            dtype=np.int64,
        )
        js = np.array([v[j] for v in vals])
        coeffs *= a[js[:, None], js[None, :]]
    return vals, coeffs


@cache
def rotate(n, x, y):
    # (t,a) -> (-(t+a), 3t-a)/2 is a three-cycle in the original plane.
    return sum(
        (-1) ** (n - x + j) * 3 ** (x - j) * comb(n - x, y - j) * comb(x, j)
        for j in range(max(0, y - n + x), min(x, y) + 1)
    )


def direct(dims, det, rows):
    # Rational replay in the original coordinates after the two-element average.
    cols = [x for x in weights(dims) if (sum(x) + det) % 2 == 0]

    def entry(x, y):
        value = 2
        for n, i, j in zip(dims, x, y, strict=True):
            value *= rotate(n, i, j)
        return value + int(x == y) * 2 ** sum(dims)

    a = fmpz_mat([[entry(x, y) for x in cols] for y in rows])
    assert a.rank() == len(rows)
    return len(rows)


def missing(w, Y, extra=False, recheck=False):
    D = Y - len(w)
    cnt = Counter(w)
    doubled = tuple(label(t) for t, n in cnt.items() if n == 2 and sum(t[:3]) % 2 == 0)
    spec = sorted(
        [(n, label(t)) for t, n in cnt.items() if label(t) not in doubled], reverse=True
    )
    dims = tuple(n for n, t in spec)
    names = [t for n, t in spec]
    vals, a = transform(dims)
    m = np.array([sum(v) for v in vals])
    limits = []
    for v in vals:
        traceless = tuple(
            sorted(doubled + tuple(t for (_, t), r in zip(spec, v) for _ in range(r)))
        )
        limits.append(len(traceless) - 2 * pairs(traceless, extra))
    reps = np.arange(len(vals))
    columns = [
        (x, j)
        for x in range(D // 2 + 1)
        for j in reps[(2 * (m + x) - D - sum(dims)) % 3 == 0]
        if 2 * x < D or 2 * j <= len(vals) - 1
    ]
    rows = [(y, idx) for idx, r in enumerate(limits) for y in range(r % 2, r, 2)]
    if extra and "1+" in names and "1-" in names:
        # For dotted orders (1,1) the entire dot-symmetric part is irrelevant.
        i = names.index("1+")
        j = names.index("1-")
        rows = [(y, idx) for y, idx in rows if vals[idx][i] != vals[idx][j]]
    if not rows:
        return 0, 0, 0
    assert max(y for y, idx in rows) <= D and D + sum(dims) <= Y < 60
    B = np.array(
        [[coefficient(D, x, y) for x in range(D + 1)] for y in range(D + 1)],
        dtype=np.int64,
    )
    y, il = np.asarray(rows).T
    x, ir = np.asarray(columns).T
    C = a[il[:, None], ir[None, :]] * B[y[:, None], x[None, :]]
    rank = nmod_mat((C % PRIME).tolist(), PRIME).rank()
    if recheck:
        direct((D,) + dims, len(doubled), [(y,) + vals[idx] for y, idx in rows])
    return len(rows) - rank, len(rows), len(columns)


def check(u, h, Y):
    count = large = total = largest = special = replay = 0
    for w in words(u, h):
        count += 1
        n = len(w)
        assert Y - n >= n - 2
        b = sum(i == 0 and j + k + p + q == 1 for i, j, k, p, q in w)
        det = sum(
            v == 2 and sum(idx[:3]) % 2 == 0 and not (idx[0] == 0 and sum(idx[1:]) == 1)
            for idx, v in Counter(w).items()
        )
        if easy(n, b, det, Y):
            continue
        large += 1
        gap, nrows, ncols = missing(w, Y)
        if gap:
            assert (u, h, Y) == (1, 3, 23) and gap == 1
            special += 1
            gap, nrows, ncols = missing(w, Y, True, True)
            replay += nrows
        assert gap == 0, (w, gap)
        total += nrows
        largest = max(largest, nrows * ncols)
    print(
        "u,h,Y; species lists, refined, extra, refined rows, largest entries, rational rows:",
        u,
        h,
        Y,
        count,
        large,
        special,
        total,
        largest,
        replay,
        flush=True,
    )
    return large, special


def run():
    assert fmpz(PRIME).is_prime()
    results = [
        check(u, h, Y)
        for u, h, Y in (
            (0, 2, 23),
            (0, 2, 24),
            (0, 3, 24),
            (0, 3, 25),
            (1, 3, 23),
            (1, 3, 24),
            (1, 3, 25),
            (2, 3, 28),
            (2, 3, 29),
        )
    ]
    assert results == [
        (6, 0),
        (4, 0),
        (4, 0),
        (1, 0),
        (335, 13),
        (207, 0),
        (83, 0),
        (107, 0),
        (38, 0),
    ]


if __name__ == "__main__":
    run()
