"""Exact bottom and top translation tests in the classical cohomology class."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
import json
from pathlib import Path
from flint import fmpz_mat

from cartesian import (
    GRAVITON,
    add,
    clean,
    delta,
    dressed,
    inputs,
    lin,
    mul,
    q0,
    source,
    translate,
)
from fans import action, act


@cache
def pairings(seq):
    if not seq:
        return ((),)
    out = set()
    for i in range(1, len(seq)):
        if i > 1 and seq[i] == seq[i - 1]:
            continue
        if seq[0] == seq[i] and seq[i] >= 4:
            continue
        for rest in pairings(seq[1:i] + seq[i + 1 :]):
            out.add(tuple(sorted(((seq[0], seq[i]),) + rest)))
    return tuple(sorted(out))


@cache
def polynomial(pairs):
    if not pairs:
        return {(): 1}
    i, j = pairs[0]
    return mul(polynomial(pairs[1:]), {(3 * i + c, 3 * j + c): 1 for c in range(3)})


def columns(m, top):
    for seq in inputs(m, top):
        for pairs in pairings(seq):
            yield polynomial(pairs)


def top_test(primary, m, order, expected):
    u = dressed(primary, m, True)
    assert not lin(u, q0)
    # One representative of the whole invariant tensor is obtained with phi_1
    # along the third axis *after* action. This projection alone suffices here.
    rows = {}
    n = 0
    for p in columns(m, True):
        if not p:
            continue
        # At most one first scalar can be consumed by the fan.
        keep = {k: v for k, v in p.items() if sum(z in (0, 1) for z in k) <= 1}
        image = action(lin(keep, q0), order)
        for k, v in image.items():
            rows.setdefault(k, {})[n] = v
        n += 1
    for k, v in action(u, order).items():
        rows.setdefault(k, {})[n] = v
    matrix = fmpz_mat(len(rows), n + 1)
    for i, v in enumerate(rows.values()):
        for j, c in v.items():
            matrix[i, j] = c
    echelon, den, rank = matrix.rref()
    assert rank == expected and den
    assert (
        all(not echelon[rank - 1, i] for i in range(n)) and echelon[rank - 1, n] == den
    )
    print(
        "m, order, inputs, rows, boundary rank, with translated threshold",
        m,
        order,
        n,
        len(rows),
        rank - 1,
        rank,
    )
    q0.cache_clear()
    act.cache_clear()


def replacement(primary):
    sol = json.loads(Path(__file__).with_name("fifth.json").read_text())
    coeff = {tuple(map(tuple, k)): Fraction(c) for k, c in sol}
    assert len(coeff) == len(sol) == 77
    allowed = {pairs for seq in inputs(3, False) for pairs in pairings(seq)}
    assert coeff.keys() <= allowed
    primitive = lin(coeff, polynomial)
    u = dressed(primary, 3, False)
    assert action(u, 5)
    corrected = Counter(u)
    corrected.subtract(lin(primitive, q0))
    corrected = clean(corrected)
    # All colours and all output flavours, with no axis restriction.
    assert len(primitive) == 8256 and len(corrected) == 48705
    assert not action(corrected, 5, False)
    print(
        "m=3 fifth cancellation, dot products, primitive terms, corrected terms, residual",
        len(sol),
        len(primitive),
        len(corrected),
        0,
    )
    act.cache_clear()
    q0.cache_clear()


def identities():
    # Delta_1 has order two. Commutation with the tree derivation has order at
    # most two. The commutator with w has order at most one.
    tests = 0
    for n in range(3):
        for w in combinations_with_replacement(range(21), n):
            p = Counter()
            add(p, w, 1)
            if not p:
                continue
            if n <= 1:
                both = Counter(lin(mul(GRAVITON, p), delta))
                both.subtract(mul(GRAVITON, lin(p, delta)))
                count = 2 * sum(x // 3 in (0, 3, 5, 6) for x in w)
                assert clean(both) == ({w: count} if count else {})
            assert lin(q0(w), delta) == lin(delta(w), q0)
            tests += 1
    assert tests == 244
    assert not lin(GRAVITON, q0)
    scalar = {(i, i): 1 for i in range(3)}
    assert lin(lin(scalar, lambda w: translate(w, 1)), lambda w: translate(w, 2)) == {
        w: 2 * v for w, v in GRAVITON.items()
    }
    for i in range(3):
        assert not lin(GRAVITON, lambda w: translate(w, i))
        for x in range(21):
            d = Counter(lin(translate((x,), i), q0))
            d.update(lin(q0((x,)), lambda w: translate(w, i)))
            # The omitted constant ghost leaves a gauge rotation on individual letters.
            j, a = divmod(x, 3)
            b, c = (a + 1) % 3, (a + 2) % 3
            add(d, (3 * i + b, 3 * j + c), 1)
            add(d, (3 * i + c, 3 * j + b), -1)
            assert not clean(d)
    print(
        "Tree, translation and trace contraction identities, unit through pairs", tests
    )


def check():
    identities()
    primary, _, _ = source()
    for m, order, rank in [(0, 2, 11), (1, 3, 31), (2, 4, 64), (4, 5, 135)]:
        top_test(primary, m, order, rank)
    replacement(primary)


if __name__ == "__main__":
    check()
