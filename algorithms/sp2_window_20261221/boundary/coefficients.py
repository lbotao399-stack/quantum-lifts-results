"""Check the ordered three-input coefficients on the full undotted alphabet used here."""

from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations, permutations, product
from collections import Counter
from runpy import run_path

slots = run_path(
    str(Path(__file__).resolve().parents[2] / "g2_d2_20261219/checks/components.py")
)
sign, inversions, averages, omega, norm, physical, component = (
    slots[k] for k in "sign inversions averages omega norm physical component".split()
)


def theta_terms(theta):
    parts = {(i, t) for i, w in enumerate(theta) for t in w}
    left = sum(map(len, theta)) + sum(
        (len(v) + 1) * len(w) for j, v in enumerate(theta) for w in theta[j + 1 :]
    )
    for bits in product((0, 1), repeat=6):
        word = tuple((j // 3 + b, j % 3) for j, b in enumerate(bits))
        if len(set(word)) != 6 or not set(word) <= parts:
            continue
        rest = tuple(parts - set(word))
        # The two residual fields are evaluated at vertices 0 and 2.
        # The product of odd differences identifies the three arguments.
        if any(j == 1 for j, _ in rest):
            continue
        u = tuple(x for j, x in rest if j == 0)
        v = tuple(x for j, x in rest if j == 2)
        yield (
            sign(left + sum(bits) + inversions(word + rest) + (1 + len(u)) * len(v)),
            u,
            v,
        )


def ordered(raw):
    out = Counter()
    for order in permutations(range(3)):
        k = sign(
            sum(
                (len(raw[i]) + 1) * (len(raw[j]) + 1)
                for h, i in enumerate(order)
                for j in order[h + 1 :]
                if i > j
            )
        )
        for c, u, v in theta_terms([raw[i] for i in order]):
            for n, d, e in omega(2):
                a, b = physical(u, d), physical(v, e)
                value = -Q(1, 12) * c * k * n * norm(a) * norm(b)
                if u:
                    # Reverse the ordered colour path to place the surplus last.
                    assert not v
                    out[order[::-1], b, a] -= value
                else:
                    out[order, a, b] += value
    return {x: y for x, y in out.items() if y}


def strips(raw, weight):
    out = Counter()
    p = sum(map(len, raw)) - 6
    for h, w in averages(raw):
        for i in (p, p + 3):
            t = w[i : i + 3]
            if set(t) != {0, 1, 2}:
                h = 0
                break
            h *= sign(inversions(t))
        if not h:
            continue
        for n, d, e in omega(2):
            a = tuple((x, 10 + 2 * j) for j, x in enumerate(d))
            b = tuple((x, 11 + 2 * j) for j, x in enumerate(e))
            if p:
                b += ((w[0], 0),)
            c, (x, y) = component((a, b))
            for order in permutations(range(3)):
                out[order, x, y] += h * weight * c * n * norm(x) * norm(y) / 6
    return {x: y for x, y in out.items() if y}


def check():
    for sizes, w in [((2, 2, 2), -1), ((1, 2, 3), Q(1, 2)), ((2, 2, 3), -2)]:
        total = active = entries = 0
        for raw in product(*(combinations(range(3), i) for i in sizes)):
            a, b = ordered(raw), strips(raw, w)
            assert a == b, (raw, list(a.items())[:2], list(b.items())[:2])
            total += 1
            active += bool(a)
            entries += len(a)
        print(
            sizes,
            "strip weight",
            w,
            "inputs",
            total,
            "active",
            active,
            "entries",
            entries,
        )
    factor = Q(1)
    for i in (3, 2, 1):
        for j in (-3, -2):
            factor *= 1 - Q(1, j - i)
    assert factor == Q(7, 2) and (12 // 2) * 4 * factor == 84
    print("crossing", factor, "colour and crossing", (12 // 2) * 4 * factor)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError()
    check()
