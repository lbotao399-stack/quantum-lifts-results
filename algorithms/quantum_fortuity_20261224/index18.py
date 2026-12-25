"""Compare the protected signed counts with upper bounds on other energies and higher ranks."""

from collections import Counter
from functools import cache
from itertools import permutations

from birth import substitute
from census import clear
from ordered18 import spaces, matrices, diagonal, first, interval
from traces18 import project, rank, echelon, integral
from twined import PHASES, index, signed


@cache
def flavour(t, sign):
    """Coinvariant for the trivial or alternating representation of permutations."""
    orbit = []
    for g in permutations(range(3)):
        ((v, k),) = substitute({t: 1}, g).items()
        r, a = project(v, -1, (-1) ** sum(p for w in v for i, p, m in w))
        assert a
        parity = sum(i > j for pos, i in enumerate(g) for j in g[pos + 1 :])
        orbit.append((r, k * a * sign**parity))
    a, b = min(orbit)
    return (None, 0) if (a, -b) in orbit else (a, b)


class Neutral:
    def __init__(self, u, sign):
        self.v = [t for t in u.v if flavour(t, sign)[0] == t]
        idx = {k: i for i, k in enumerate(self.v)}
        self.positions = {}
        self.selected = [u.idx[t] for t in self.v]
        for i, t in enumerate(u.v):
            j, s = flavour(t, sign)
            if s:
                self.positions[i] = idx[j], s
        self.spin = [
            a for _, a, _ in echelon([integral(self.proj(x)) for x in u.spin]).values()
        ]
        self.rel = [integral(self.proj(z)) for z in u.rel]
        self.n = len(self.v) - len(self.spin)
        self.fin = len(self.v) - rank(self.spin + self.rel)

    def proj(self, r):
        u = Counter()
        for i, x in r.items():
            if i in self.positions:
                j, s = self.positions[i]
                u[j] += x * s
        return {i: x for i, x in u.items() if x}

    def constraints(self, finite):
        # Only the universal ranks use stacked elimination on these rows.
        assert not finite
        return self.spin


def restrict(rows, matrix, sign):
    small = [(Neutral(a, sign), Neutral(b, sign)) for a, b in rows]
    columns = []
    for p, (a, b) in enumerate(small):
        columns.append(
            [
                (
                    b.proj(matrix[p][i][0]),
                    small[p + 1][1].proj(matrix[p][i][1]) if p < 3 else {},
                )
                for i in a.selected
            ]
        )
    return small, columns


def large(low, middle):
    # Ignoring any incoming lift is safe for an upper bound.
    inc = sum(diagonal(*low, False))
    r, d = first(*middle, False)
    n = sum(v.n for v, _ in middle[0]) - inc
    return n - sum(r) - sum(d), n - interval(*middle, 0, 3, False)


def small_top(rows, matrix):
    v = rows[0][1]
    return len(v.v) - rank(v.spin + v.rel + [integral(a) for a, _ in matrix[0]])


def sector(phase):
    for grade in (3, 5):
        r = spaces(-1, phase, grade - 1)
        t = spaces(-1, phase, grade)
        inc = diagonal(r, matrices(r, classical=True), True)
        out = diagonal(t, matrices(t, classical=True), True)
        assert all(v.fin == x + y for (v, _), x, y in zip(t, inc, out, strict=True))
    data = []
    for j in (6, 7, 8):
        rows = spaces(-1, phase, j)
        data.append((rows, matrices(rows, classical=(j == 6))))
    low, mid, high = data
    top = small_top(*high)
    r, d = first(*high, True)
    assert sum(v.fin for _, v in high[0]) - sum(r) - sum(d) == top
    all_three = (top, *large(low, mid))
    parts = []
    if phase != PHASES[-1]:
        for sign in (1, -1):
            parts.append(
                (
                    small_top(*restrict(*high, sign)),
                    *large(restrict(*low, sign), restrict(*mid, sign)),
                )
            )
    return [all_three] + parts


def main():
    index()
    data = []
    for phase in PHASES:
        values = sector(phase)
        print("Phase", phase, "top at four, stable after d1 and d2", values, flush=True)
        data.append(values)
        flavour.cache_clear()
        clear()
    neutral = [
        tuple(map(sum, zip(*(v[j] for v in data[:3]), strict=True))) for j in range(3)
    ]
    doublet = tuple((a - b - c) // 2 for a, b, c in zip(*neutral, strict=True))
    resolved = neutral[1:] + [doublet, data[3][0]]
    assert resolved == [(1, 21, 17), (24, 5, 5), (21, 20, 18), (21, 20, 18)]
    odd = sum(signed(4, -1).values())
    swap = sum(signed(4, -1, True).values())
    # Diagonal with eigenvalues 1, omega, omega^2.
    phase_sum = Counter()
    for (_, _, ph), x in signed(4, -1).items():
        phase_sum[(ph[1] - ph[2]) % 3] += x
    assert phase_sum[1] == phase_sum[2]
    three = phase_sum[0] - phase_sum[1]
    assert three == 5
    count = (odd + 8 * three) // 9
    m = (odd - three) // 9
    indices = [(count + swap) // 2, (count - swap) // 2, m, m]
    assert indices == [19, 29, 43, 43]
    mult = [1, 1, 2, 6]
    totals = [
        sum(x * v[j] for x, v in zip(mult, resolved, strict=True)) for j in range(3)
    ]
    assert totals == [193, 186, 166]
    bounds = []
    for j in (1, 2):
        lower = [
            max(0, s - t[0] - t[j]) for s, t in zip(indices, resolved, strict=True)
        ]
        bounds.append(sum(x * y for x, y in zip(mult, lower, strict=True)))
        print("Conditional lower bound through d" + str(j), lower, bounds[-1])
    assert bounds == [16, 33]


if __name__ == "__main__":
    main()
