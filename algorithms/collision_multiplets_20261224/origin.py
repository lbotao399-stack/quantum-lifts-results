"""Principal weights, all-excitation inequalities and the reflected overflow identity."""

from collections import Counter
from functools import cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "root_collision_20261224"))
from degrees import character  # noqa: E402


@cache
def signed_orbit(g, a, c):
    pending = [(1, a, c)]
    seen = set(pending)
    while pending:
        sign, x, y = pending.pop()
        for i, j in ((g // 2 * y - x - 1, y), (x, x - y - 1)):
            entry = (-sign, i, j)
            if entry not in seen:
                seen.add(entry)
                pending.append(entry)
    assert len(seen) == 2 * g and len({(x, y) for _, x, y in seen}) == 2 * g
    return seen


@cache
def other(g, cost):
    # Coefficients of the nonsimple roots with total excess cost.
    if cost < 0:
        return Counter()
    if g == 3:
        return Counter({(cost, cost): 1})
    p, q = [(2, 1), (3, 1), (3, 2)][g - 4]
    r = other(g - 1, cost).copy()
    r.update({(i + p, j + q): v for (i, j), v in other(g, cost - p - q + 1).items()})
    return r


def cancellations(g):
    tests = overflows = cases = 0
    for c in range(1, 36):
        for a in range(max(c, (g // 2 * c + 1) // 2), 2 * c + 1):
            cases += 1
            for d in range(c, a + c + 1):
                alt = 0
                for sign, x, y in signed_orbit(g, a, c):
                    assert y <= c and x - y - 1 <= c
                    if x + y < d:
                        continue
                    tests += 1
                    excluded = 0
                    for (p, q), val in other(g, x + y - d).items():
                        assert p <= x
                        if q > y:
                            excluded += val
                    # A second expression using the weights p-1 alone.
                    L = max(0, x - d)
                    if g == 3:
                        guess = int(L > 0)
                    if g == 4:
                        guess = L
                    if g == 6:
                        guess = sum((s + 1) * (L - 2 * s) for s in range((L + 1) // 2))
                    assert excluded == guess
                    alt += sign * excluded
                    overflows += excluded > 0
                assert alt == 0
    assert overflows
    print(
        "Coxeter number, dominant weights, shifted partition tests, with overflow:",
        g,
        cases,
        tests,
        overflows,
    )


def raw(g, B, u):
    vals = []
    for h in range(3):
        x = character(B - u, u, u, h, g)
        y = character(B - u, u + 1, u - 1, h, g) if u else Counter()
        assert not (y - x)
        vals.append(max(x - y))
    return vals


def kmin(g, m, product=False):
    return {3: 15 if product else 11, 4: 20, 6: 36}[g] + 2 * (g - 1) * (m - 1)


def shifts(g):
    length = {3: 5, 4: 4, 6: 6}[g]
    start = [raw(g, 6, 0), raw(g, 8, 1)]
    excess = sum(max(0, 2 * (w + 1) - g) for w in [1] + list(range(1, g)))
    assert excess == {3: 5, 4: 6, 6: 12}[g]
    margins = []
    for m in range(1, 81):
        b = 6 + 2 * m
        k = kmin(g, m)
        p = kmin(g, m, True)
        assert k + b + 4 == g * b - int(g == 3)
        for B, u, theta in [
            (b - 2, 0, p + b - 2 - 2 * (length - 2)),
            (b, 0, k + b + 2),
            (b, 1, k + b + 1),
        ]:
            base = 6 + 2 * u
            v = [i + g * (B - base) for i in start[u]]
            if m <= 3:
                assert all(x <= y for x, y in zip(raw(g, B, u), v, strict=True))
            incoming = (g * B + g * u + excess + 2 * B) // 2 - 1
            total = max(v[2], v[1] - 1, v[0] - g)
            limit = theta + g + 1
            cone = 2 * B + 2 + 2 * u + g - 1
            needed = max(incoming, cone, total if (g, u) != (3, 1) else 0)
            if m == 1:
                margins.append(limit - needed)
            assert limit >= needed
    print(
        "Coxeter number, starting linear weights, margins for undressed, source, first:",
        g,
        start,
        margins,
    )


def run():
    for g in (3, 4, 6):
        cancellations(g)
        shifts(g)


if __name__ == "__main__":
    run()
