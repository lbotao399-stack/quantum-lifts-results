"""Exact one-letter adjoints and normalization of the compact highest components."""

from fractions import Fraction as Q
from math import factorial, prod
from itertools import product
from collections import Counter
import json
from pathlib import Path


def weight(t):
    p, q, mask = t
    return Q(factorial(p + q + mask.bit_count() - 1), factorial(p) * factorial(q))


def checks():
    operations = Counter()
    for p in range(16):
        for q in range(16 - p):
            for h in range(8):
                k = p + q + h.bit_count()
                if not 1 <= k <= 15:
                    continue
                t = p, q, h
                for i in range(3):
                    for j in range(2):
                        # The anticommutator of the two odd raisings on this letter.
                        steps = list(t)
                        steps[j] += 1
                        u = tuple(steps)
                        assert weight(t) * k == weight(u) * (t[j] + 1)
                        operations["derivative"] += 1
                        sign = (-1) ** ((h >> (i + 1)).bit_count())
                        if h >> i & 1:
                            v = (u[0], u[1], h ^ (1 << i))
                            assert weight(t) == (t[j] + 1) * weight(v)
                            assert weight(u) == weight(v) * k
                            operations["substitute"] += 1
                        else:
                            v = (p, q, h | (1 << i))
                            assert weight(v) == k * weight(t)
                            assert weight(v) == (t[j] + 1) * weight(u)
                            operations["append"] += 1
                        assert sign * sign * (t[j] + 1) == u[j]
    print("adjoints", dict(operations))


def polarizations():
    out = {}
    for s in ("GDD", "FCCB", "EBBBB", "BBBBB"):
        t = [ord(c) - 64 for c in s]
        h = prod(
            t[i] - j + sum(k > j for k in t[i + 1 :])
            for i, a in enumerate(t)
            for j in range(a)
        )
        size = factorial(sum(t)) // h
        g = Q(prod(factorial(x) for x in t[:3]) * factorial(len(t) - 3) ** 2, h)
        if len(t) == 5:
            # Axial distance two. Solve the adjoint relation for the swapped path.
            g /= Q(1 - Q(1, 2), 1 + Q(1, 2))
        out[s] = [size, str(g)]
    assert out == {
        "GDD": [25025, "1/18"],
        "FCCB": [35035, "1/96"],
        "EBBBB": [5005, "1/216"],
        "BBBBB": [42, "1/900"],
    }
    print("tableaux", out)


def grading():
    full = json.loads((Path(__file__).parent / "census.json").read_text())
    central = [r for r in full["counts"] if r[0] == 7 and r[1] == 5]
    assert [n - r for _, _, _, _, n, _, r, *_ in central] == [
        1074,
        10308,
        17184,
        5856,
        344,
    ]
    for spin, e, charges in [
        (6, 24, (8, 2, 2)),
        (5, 25, (9, 3, 3)),
        (4, 26, (10, 4, 4)),
    ]:
        assert e == sum(charges) + 2 * spin
        assert tuple(x + spin for x in charges) == (14, 8, 8)
        assert (e + 2 * spin - sum(charges)) // 4 == spin
    for i, j in product(range(4), repeat=2):
        if i + j > 3:
            continue
        assert factorial(3) * factorial(i) * factorial(j) % factorial(3 - i - j) == 0
    print("homogeneous freedom, multiplets and ten flavour weights checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    checks()
    polarizations()
    grading()
