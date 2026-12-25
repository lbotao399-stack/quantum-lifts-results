"""Rebuild every lower test, compare power sums by direct determinant pairing,
and check the seventh-order native combination by a second arithmetic path."""

from collections import Counter
from functools import cache
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path
from hashlib import sha256
import json, sys

import sympy as sp

import so19
from check_resolvent import independent_rows
from projection import weights
from cartan_rank import partitions

HERE = Path(__file__).resolve().parent


def power_pairing(s):
    # Apply differential operators in symmetric Gram coefficients to
    # det(G)^(s/2). Trace powers contract the resulting slots into cycles.
    h = s // 2

    def pair(i, j):
        return 3 * min(i, j) + max(i, j)

    terms = {(): 1}
    for _ in range(h):
        new = Counter()
        for p in permutations(range(3)):
            sign = (-1) ** sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
            word = tuple(pair(i, p[i]) for i in range(3))
            for w, c in terms.items():
                new[tuple(sorted(w + word))] += c * sign
        terms = new

    det = {}
    for w, c in terms.items():
        det[w] = F(
            c * prod(factorial(x) for x in Counter(w).values()),
            2 ** sum(e % 4 != 0 for e in w),
        )

    @cache
    def trace(k):
        d = Counter()
        for v in product(range(3), repeat=k):
            d[tuple(sorted(pair(x, y) for x, y in zip(v, v[1:] + v[:1])))] += 1
        return d

    num = 0
    for t in reversed(partitions(3 * h)):
        d = {(): 1}
        for k in t:
            a = Counter()
            for u, x in d.items():
                for v, y in trace(k).items():
                    a[tuple(sorted(u + v))] += x * y
            d = a
        raw = sum(c * det.get(w, 0) for w, c in d.items())
        v = sum(w * prod(sum(b**i for b in pt) for i in t) for pt, w in weights(s))
        if num == 0:
            assert v and raw
            ratio = raw / v
        assert raw == ratio * v
        num += 1
    return num


def run():
    data = so19.check()
    assert [power_pairing(k) for k in (2, 4)] == [3, 11]
    relation = [
        F(a)
        for a in (
            "-21/2",
            "217/4",
            "21/8",
            "-63/4",
            "7",
            "9",
            "-7/48",
            "-5/2",
            "7/12",
            "0",
            "1",
        )
    ]
    for w in [data["pure"], *data["evaluations"]]:
        assert sum(F(a) * b for a, b in zip(w, relation)) == 0
    assert sp.Matrix(data["evaluations"])[:, :10].det() != 0
    native = next(
        r
        for r in json.loads((HERE / "upper.json").read_bytes())["cases"]
        if r["N"] == 19
    )
    independent_rows(native)
    hit = -F(1, 4) / F(native["native_relation_weights"][-1])
    assert hit == F(73741860864000, 17)
    data["hit"] = dict(order=7, coefficient=str(hit), power_sum_checks=14)
    files = [
        "so19.py",
        "projection.py",
        "low_moments.py",
        "moments.py",
        "poles.py",
        "cartan_rank.py",
        "upper.json",
        "verify_first_hit.py",
        "check_resolvent.py",
        "LOWER.md",
        "RELATIONS.md",
        "RESOLVENT.md",
        "FIRST_INVISIBLE.md",
        "../n4_d2_20261219/WARD.md",
    ]
    data["sha256"] = {p: sha256((HERE / p).read_bytes()).hexdigest() for p in files}
    return data


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    path = HERE / "first_hit.json"
    if sys.argv[1:] == ["--write"]:
        path.write_text(data)
    else:
        assert path.read_text() == data
    print(
        "SO(19) S^10 first hit d7. All earlier relation columns and the native coefficient verified."
    )
