"""Finish the SU(3) first rank at level 70 before flavour projection."""

from pathlib import Path
import sys
import numpy as np
from flint import fmpz_mat
from check import coefficient

BASE = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(BASE / "su3_edge_20261224"), str(BASE / "su3_collision_20261224")]
sys.path.insert(0, str(BASE / "collision_multiplets_20261224"))
from flavour import polar  # noqa: E402
from counts import odd_basis, series  # noqa: E402
from preceding import eliminate  # noqa: E402
from cartan import (  # noqa: E402
    clear,
    rows,
    normalize,
    symmetric,
    pair,
    lists,
    charge,
    trans,
    mul,
)
from verify import invariant_test  # noqa: E402

WIDTH = 58
PRIME = 18000041


def recover():
    # The prime only supplies an upper bound and candidate integer rows.
    X, C, M, piv = eliminate(PRIME)
    free = sorted(set(range(68)) - set(piv))
    assert len(free) == WIDTH and 68 * PRIME**2 < 2**62
    kernel = np.eye(68, dtype=np.int64)[:, free]
    kernel[piv, :] = -M[:, free] % PRIME
    assert not (np.array(C) @ kernel % PRIME).any()
    values = {}
    units = {}
    for k, x in X.items():
        v = x @ kernel % PRIME
        if not v.any():
            continue
        s = 126 * pow(3, 9 - len(k[1]) // 2, PRIME) % PRIME
        y = (s * v + PRIME // 2) % PRIME - PRIME // 2
        if np.count_nonzero(y) == 1:
            units[int(np.argmax(abs(y)))] = y.tolist()
        values[k] = y
    assert len(units) == WIDTH
    assert fmpz_mat(list(units.values())).det() != 0
    clear()
    return values


def exact(values):
    maximum = int(np.max(np.abs(list(values.values()))))
    assert (len(values), maximum) == (153452, 8447712)
    seen = rotations = paired = omitted = 0
    zero = np.zeros(WIDTH, dtype=np.int64)
    for word in lists(8):
        data, dims = rows(word[1:])
        active = False
        for k, *_ in data:
            seen += int(k in values)
            active |= k in values
            if symmetric(k):
                assert k not in values
                omitted += 1
            c, u = k
            z = pair(u)
            if z:
                paired += 1
                assert sum(map(abs, z.values())) * maximum < 2**62
                r = sum(
                    (a * values[c, w] for w, a in z.items() if (c, w) in values),
                    start=zero,
                )
                assert not r.any()
        if active:
            invariant_test(data, dims, values, width=WIDTH)
            rotations += 1
    assert seen == len(values) and rotations == 676
    print(
        "Width, active rows, maximum integer, Weyl blocks, product rows, spin rows",
        WIDTH,
        seen,
        maximum,
        rotations,
        paired,
        omitted,
    )
    clear()


def multiply_threshold(state, z):
    m, powers, translations, centre = state
    assert not m
    for i, a in enumerate(translations):
        if a:
            z = trans(z, 1 << i)
    for i, n in enumerate(powers):
        a = 1 << i
        w = trans(trans({(a, a): 1}, 1 << ((i + 1) % 3)), 1 << ((i + 2) % 3))
        for _ in range(n):
            z = mul(w, z)
    c = tuple(
        sorted(
            x
            for x, j in zip((1, 2, 4, 6, 3, 5, 7), centre, strict=True)
            for _ in range(j)
        )
    )
    return {(c, k): x for k, x in z.items()}


def evaluate(values):
    z = coefficient()
    for k in (1, 2):
        assert not trans(z, 2 * k, k)
    basis = list(odd_basis(9))
    assert (
        len(set(basis))
        == len(basis)
        == sum(n for (h, m, r), n in series().items() if h == 3)
        == 125
    )
    first = threshold = 0
    late = []
    total = 0
    for state in basis:
        m, w, tr, s = state
        if m:
            if sum(w) < 2:
                first += 1
            else:
                late.append(state)
            continue
        threshold += 1
        p = multiply_threshold(state, z)
        r = np.zeros(WIDTH, dtype=object)
        assert p
        for (c, u), v in p.items():
            assert (
                charge(c + u) == (18, 7, 7, 1, 1)
                and len(c + u) == 21
                and len(u) % 2 == 0
            )
            assert normalize(c) == (c, 1) and normalize(u) == (u, 1)
            if (c, u) in values:
                r += v * 3 ** (len(u) // 2) * values[c, u].astype(object)
        assert not r.any()
        total += len(p)
    assert first == 34 and threshold == 90
    assert late == [(1, (2, 0, 0), (0, 0, 0), (9, 0, 0, 0, 0, 0, 0))]
    print(
        "Threshold inputs, terms, pairings, nonzero",
        threshold,
        total,
        WIDTH * threshold,
        0,
    )
    print("Odd block size, first rank, delayed input", len(basis), first, late[0])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    X = recover()
    exact(X)
    evaluate(X)
    size, entries = polar(9)
    assert size == 468 and dict(entries)[6, 5500] == 36
    print("Polarized at 74, weight block dimensions and determinants", size, entries)
