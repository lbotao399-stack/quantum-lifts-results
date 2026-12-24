"""Level 18. Independent singlet counts from colour permutations, with and without transpose."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import factorial, prod

PHASES = ((0, 0, 0), (1, 1, 1), (2, 2, 2), (1, 2, 0))


@cache
def partitions(n, limit=9):
    if n == 0:
        return ((),)
    return tuple(
        (k,) + r for k in range(min(limit, n), 0, -1) for r in partitions(n - k, k)
    )


def centralizer(cycles):
    return prod(k**v * factorial(v) for k, v in Counter(cycles).items())


@cache
def characters(cycles):
    """Multiply successive power sums by shifting one power in an alternant."""
    if not cycles:
        return {(): 1}
    n = sum(cycles)
    answer = Counter()
    for shape, x in characters(cycles[1:]).items():
        start = [(shape[j] if j < len(shape) else 0) - j for j in range(n)]
        for i in range(n):
            powers = start.copy()
            powers[i] += cycles[0]
            if len(set(powers)) != n:
                continue
            position = sum(k > powers[i] for k in powers)
            powers.sort(reverse=True)
            new = tuple(v + j for j, v in enumerate(powers) if v + j)
            answer[new] += x * (-1) ** (i - position)
    assert sum(x * x for x in answer.values()) == centralizer(cycles)
    return {s: x for s, x in answer.items() if x}


@cache
def colour(cycles, n, transpose):
    """Trace on colour invariants of traceless matrices before grading the letters."""
    if transpose:
        square = tuple(
            sorted(
                (a for b in cycles for a in ((b,) if b % 2 else (b // 2, b // 2))),
                reverse=True,
            )
        )
        result = sum(x for r, x in characters(square).items() if len(r) <= n)
    else:
        result = sum(x * x for r, x in characters(cycles).items() if len(r) <= n)
    # Decomposing each matrix into an adjoint and a scalar deletes whole cycles.
    for mask in range(1, 1 << len(cycles)):
        result -= colour(
            tuple(a for j, a in enumerate(cycles) if not (mask >> j) & 1), n, transpose
        )
    return result


@cache
def letters(k, transpose, swap):
    """One k-cycle. Fermionic signs already include the index sign."""
    out = Counter()
    for i in range(8):
        if swap and k % 2 and i in (1, 2, 4, 5):
            continue
        slots = 1 if i < 3 else 2 if i < 6 else 3 if i == 6 else 0
        sign = (1 if i < 3 or i == 6 else -1) * (
            (-1) ** k if i >= 6 and transpose else 1
        )
        phase = tuple(
            (k * (1 if i < 3 else -1)) % 3 if i < 6 and i % 3 == a and not swap else 0
            for a in range(3)
        )
        # For spin zero only magnetic weights zero and one are needed.
        for p in range(5):
            for m in range(4):
                if i == 7 and not p + m:
                    continue
                j = k * (2 * slots + 3 * (p + m))
                if j <= 18:
                    out[j, k * p, k * m, phase] += sign
    return out


@cache
def polynomial(cycles, transpose, swap):
    if not cycles:
        return {(0, 0, 0, (0, 0, 0)): 1}
    v = Counter()
    for (j, p, m, ph), a in polynomial(cycles[1:], transpose, swap).items():
        for (d, g, h, f), b in letters(cycles[0], transpose, swap).items():
            if j + d <= 18 and p + g <= 4 and m + h <= 3:
                v[
                    j + d,
                    p + g,
                    m + h,
                    tuple((x + y) % 3 for x, y in zip(ph, f, strict=True)),
                ] += a * b
    return {k: x for k, x in v.items() if x}


@cache
def signed(n, sign, swap=False, level=18, twice_spin=0):
    assert (level, twice_spin) in ((18, 0), (15, 1), (12, 0))
    z = Counter()
    for length in range(2, 10):
        for cycles in partitions(length):
            for transpose in (0, 1):
                c = Fraction(
                    sign**transpose * colour(cycles, n, transpose),
                    2 * centralizer(cycles),
                )
                for (j, p, m, ph), x in polynomial(cycles, transpose, swap).items():
                    if j == level and p - m in (twice_spin, twice_spin + 2):
                        z[length, (p + m) // 2, ph] += (
                            c * x * (1 if p - m == twice_spin else -1)
                        )
    assert all(x.denominator == 1 for x in z.values())
    if not swap:
        # The fermion parity is letter number plus scalar slots, modulo two.
        assert all(
            x * (-1) ** (y + (level - 3 * (2 * p + twice_spin)) // 2) >= 0
            for (y, p, ph), x in z.items()
        )
    return Counter({k: int(x) for k, x in z.items() if x})


def index():
    v = signed(4, -1)
    by_phase = Counter()
    for (_, _, phase), x in v.items():
        by_phase[phase] += x
    assert sorted(by_phase.values()) == [6] + [43] * 6 + [61, 67]
    totals = [sum(signed(4, s).values()) for s in (-1, 1)]
    swapped = [sum(signed(4, s, True).values()) for s in (-1, 1)]
    assert totals == [392, -352] and swapped == [-10, 20]
    print("Level 18 spin zero, C minus and plus", totals, "swap", swapped)
    print("Negative C by phase", [by_phase[ph] for ph in PHASES])


if __name__ == "__main__":
    index()
