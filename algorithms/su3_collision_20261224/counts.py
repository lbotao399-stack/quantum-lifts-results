"""Complete derivative-free three-colour source. Only published block characters enter."""

from collections import Counter
from itertools import product
from math import comb

OTHER = (8, 8)
LETTERS = tuple(x for x in product(range(2), repeat=3) if x != (0, 0, 0))


def odd_basis(k):
    """Use all placements of the graviton flavours and translation set."""
    for m, r in product(range(3), range(5)):
        x = 4 + 2 * m + r
        if x > 8:
            continue
        length = 7 + 2 * m + 2 * r
        for i in range(r + 1):
            for j in range(r - i + 1):
                w = (i, j, r - i - j)
                for trans in product(range(2), repeat=3):
                    q = tuple(x + a + b for a, b in zip(w, trans))
                    deficit = 3 - (length - q[0])
                    if deficit < 0:
                        continue
                    # Central x23, x12 and x13 are odd. x2, x3, x123 and t are even.
                    for h23, h12, h13 in product(range(2), repeat=3):
                        u = 8 - q[1] - h23 - h12
                        v = 8 - q[2] - h23 - h13
                        if min(u, v) < 0 or (u + v - deficit + h23) % 2:
                            continue
                        f = (u + v - deficit + h23) // 2
                        x2, x3 = u - f, v - f
                        if min(f, x2, x3) < 0:
                            continue
                        t = k + 10 - q[0] - f - h12 - h13
                        spectators = (t, x2, x3, h23, h12, h13, f)
                        assert t >= 0
                        assert length + sum(spectators) == k + 13
                        assert (sum(spectators) - k) % 2 == 0
                        yield m, w, trans, spectators


def series():
    """Independent product series, after suppressing t. Keys are b,c,h,m,r."""
    f = Counter({(4, 4, 3, 0, 0): 1})
    # Excitation, three graviton factors, three translations, six central spectators.
    factors = [
        ((2, 2, 0, 1, 0), 2),
        ((1, 1, 0, 0, 1), 4),
        ((2, 1, 1, 0, 1), 4),
        ((1, 2, 1, 0, 1), 4),
        ((0, 0, -1, 0, 0), 1),
        ((1, 0, 0, 0, 0), 1),
        ((0, 1, 0, 0, 0), 1),
    ]
    for a, b, c in LETTERS:
        if b + c:
            factors.append(((b, c, 1 - a, 0, 0), 1 if (a + b + c) % 2 == 0 else 4))
    for step, cap in factors:
        g = Counter()
        for key, value in f.items():
            for n in range(cap + 1):
                dest = tuple(x + n * y for x, y in zip(key, step))
                if max(dest[:2]) <= 8:
                    g[dest] += value
        f = g
    return Counter(
        {(h, m, r): v for (b, c, h, m, r), v in f.items() if (b, c) == OTHER}
    )


def check_odd():
    a = list(odd_basis(24))
    assert len(set(a)) == len(a)
    assert [(m, w, v, s[1:]) for m, w, v, s in a] == [
        (m, w, v, s[1:]) for m, w, v, s in odd_basis(25)
    ]
    table = Counter((m, sum(w)) for m, w, _, _ in a)
    counts = series()
    assert table == {(m, r): v for (h, m, r), v in counts.items() if h == 3}
    assert table == {
        (0, 0): 20,
        (0, 1): 28,
        (0, 2): 27,
        (0, 3): 14,
        (0, 4): 1,
        (1, 0): 19,
        (1, 1): 14,
        (1, 2): 1,
        (2, 0): 1,
    }
    late = [row for row in a if row[0] and sum(row[1]) >= 2]
    assert late == [(1, (2, 0, 0), (0, 0, 0), (24, 0, 0, 0, 0, 0, 0))]
    print("odd block (m,r):", sorted(table.items()))
    print("delayed restriction at k=24:", late[0])
    return series_by_length()


def series_by_length():
    counts = series()
    return Counter(
        {h: sum(x for (i, m, r), x in counts.items() if i == h) for h in range(17)}
    )


def molien(first, kind):
    # Traces on the two-dimensional diagonal representation for 1, (12), (123).
    f = Counter({(0, 0, 0, 0): 1})
    for a, b, c in LETTERS:
        odd = (a + b + c) % 2 == 0
        g = Counter()
        for (i, j, third, h), coeff in f.items():
            cap = min(
                z for z, bit in zip((first - i, 8 - j, 8 - third), (a, b, c)) if bit
            )
            if odd:
                cap = min(cap, 2)
            for n in range(cap + 1):
                if odd:
                    t = (comb(2, n), (1, 0, -1)[n], (1, -1, 1)[n])[kind]
                else:
                    t = (n + 1, int(n % 2 == 0), (1, -1, 0)[n % 3])[kind]
                if coeff * t:
                    g[i + a * n, j + b * n, third + c * n, h + (1 - a) * n] += t * coeff
        f = g
    return [f[first, 8, 8, h] for h in range(17)]


def cartan_other():
    # One diagonal direction, omit the first scalar. Retain each species.
    for f in range(9):
        for x23, x12, x13 in product(range(2), repeat=3):
            for x2 in range(9 - f - x23 - x12):
                for x3 in range(9 - f - x23 - x13):
                    b = x2 + x12 + x23 + f
                    c = x3 + x13 + x23 + f
                    h = x2 + x3 + x23
                    yield b, c, h, x12 + x13 + f, x2 + x3, f, x23 + x12 + x13


def diagonal_defect(first):
    """All W' monomials versus the even leading monomials of the block chart."""
    center = Counter(row[:4] for row in cartan_other())
    by_charge = {}
    for (b, c, h, a), mult in center.items():
        by_charge.setdefault((b, c), []).append((h, a, mult))
    all_terms, small, trace = Counter(), Counter(), Counter()
    for b, c, h, a, x, f, odd in cartan_other():
        for ch, ca, coeff in by_charge[8 - b, 8 - c]:
            # power of a on the simple block has parity fixed by its length
            largest = first - a - ca
            parity = (x + f + odd) % 2
            assert largest >= f + odd  # deficit has stabilized
            all_terms[h + ch] += coeff * ((largest - parity) // 2 + 1)
            small[h + ch] += coeff * max(0, (f + odd - x - parity) // 2)
            # Omit the x1 x23 pivot of the trace at degree (1,1,1).
            if (x, f, odd, a, b, c) == (0, 0, 1, 0, 1, 1):
                trace[h + ch] += coeff
    return all_terms, small, trace


def all_lengths(k, odds):
    first = k + 10
    traces = [molien(first, j) for j in range(3)]
    wall, small, trace = diagonal_defect(first)
    result = []
    for h, (identity, swap, cycle) in enumerate(zip(*traces)):
        assert identity + swap == 2 * wall[h]
        num = identity + 3 * swap + 2 * cycle
        assert num % 6 == 0
        full = num // 6
        even = full - small[h] - trace[h]
        assert even >= 0
        result.append(even + odds[h])
        if h == 3:
            assert (identity, swap, cycle) == (
                21200 + 760 * (k - 24),
                0,
                (-1, 3, -2)[k % 3],
            )
            assert (small[h], trace[h]) == (910, 4)
            assert odds[h] == 125
            print(
                "k, three traces, W', W, even, odd, E1, E2, E3:",
                k,
                identity,
                swap,
                cycle,
                wall[h],
                full,
                even,
                odds[h],
                result[h],
                result[h] - 34,
                result[h] - 35,
            )
    return result


def run():
    odds = check_odd()
    values = {}
    for k in (24, 25, 26, 27):
        values[k] = all_lengths(k, odds)
    assert values[27][3] - values[24][3] == 380
    print("k=24 all lengths Y=34..50:", values[24])
    return values


if __name__ == "__main__":
    run()
