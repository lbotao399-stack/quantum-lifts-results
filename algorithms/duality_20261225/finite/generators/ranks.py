"""Independent sparse rational products for the monomial groups."""

from collections import Counter
from fractions import Fraction
from functools import cache
import csv
from counts import BASE, GROUPS, result, tag
from groups import eigen
from mixed import rank


@cache
def triples(d):
    return [(i, j, d - i - j) for i in range(d + 1) for j in range(d + 1 - i)]


def orbit(g, m):
    s, n = g
    i, j, k, slot = m
    w = i - j + int(slot == 0) - int(slot == 1)
    if s == "T":
        p = [i + int(slot == 0), j + int(slot == 1), k + int(slot == 2)]
        if len({x % 2 for x in p}) != 1:
            return {}
        keys = {
            (i, j, k, slot),
            (k, i, j, (slot + 1) % 3 if slot >= 0 else -1),
            (j, k, i, (slot + 2) % 3 if slot >= 0 else -1),
        }
        return dict.fromkeys(keys, 1) if m == min(keys) else {}
    if w % (2 * n if s == "2D" else n):
        return {}
    if s == "C":
        return {m: 1}
    other = (j, i, k, 1 - slot if slot in (0, 1) else slot)
    a = (-1) ** (j + int(slot == 1) if s == "2D" else k + int(slot == 2))
    if other < m or (other == m and a < 0):
        return {}
    return {m: 1, other: a}


def gradient(p):
    out = {}
    for (i, j, k, slot), c in p.items():
        assert slot == -1
        for a, x in enumerate((i, j, k)):
            if x:
                key = (i - int(a == 0), j - int(a == 1), k - int(a == 2), a)
                out[key] = x * c
    return out


@cache
def basis(g, d, vector):
    if vector and d == 2:
        return [gradient(p) for p in basis(g, 3, False)]
    slots = range(3) if vector else [-1]
    return [v for w in triples(d) for slot in slots if (v := orbit(g, w + (slot,)))]


def multiply(p, v):
    out = Counter()
    for (i, j, k, u), a in p.items():
        assert u == -1
        for (x, y, z, t), b in v.items():
            out[i + x, j + y, k + z, t] += a * b
    return out


def products(g, d):
    for h in range(2, d, 2):
        for p in basis(g, h, False):
            for v in basis(g, d - h, True):
                yield multiply(p, v)


@cache
def character(g, d, vector):
    weights = (-1, 0, 1) if vector else (0,)
    return sum(
        (eigen(g, i - j + w) for i, j, k in triples(d) for w in weights), Fraction()
    )


def check(g, limit):
    predicted = result(g)
    assert max(predicted) <= limit
    total = 0
    for d in range(2, limit + 1, 2):
        size = len(basis(g, d, True))
        if g[0] != "T":
            ch = character(g, d, True) if d > 2 else character(g, 3, False)
            assert size == ch and len(basis(g, d, False)) == character(g, d, False)
        product_rank = rank(products(g, d))
        diff = size - product_rank
        assert diff == predicted[d], (g, d, size, product_rank, predicted[d])
        total += product_rank
    print("rational", tag(g), limit, total, sum(predicted.values()))
    basis.cache_clear()


def tables():
    with (BASE / "data/overview.csv").open() as f:
        data = {r["group"]: r for r in csv.DictReader(f)}
    assert set(data) == set(map(tag, GROUPS)) and len(data) == 49
    for g in GROUPS:
        row = data[tag(g)]
        r = result(g)
        assert r[2] == int(row["primitive"])
        assert (
            r[4]
            == int(row["mixed_parent"]) - int(row["mixed_local"])
            == int(row["extra"])
        )
    with (BASE.parent / "level34/data/levels.csv").open() as f:
        levels = {int(r["j"]): int(r["outside"]) for r in csv.DictReader(f)}
    assert (
        all(i in levels and levels[i] == 0 for i in range(2, 30)) and levels[30] == 10
    )
    print(
        len(data), "prior projections matched at both degrees. Parent at 30", levels[30]
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    tables()
    for s, n in GROUPS:
        if s in ("C", "D", "2D", "T"):
            check((s, n), max(12, 2 * n + 6))
