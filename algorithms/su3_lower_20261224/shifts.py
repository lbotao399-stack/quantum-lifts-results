"""Degree bounds after cancelling the constant entries at the scalar origin."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "su3_collision_20261224"))
from counts import odd_basis, diagonal_defect, molien, series  # noqa: E402
from bounds import maxima  # noqa: E402


def slots(b, p, q):
    for i, j, k, r, s in product(
        range(2), range(2), range(2), range(p + 1), range(q + 1)
    ):
        if j + k + r + s:
            yield i, (j, k, r, s, 1 - i), (i + j + k) % 2 == 0


@cache
def character(b, p, q, h):
    # Cohomology of the split linear in the regular nilpotent, before invariants.
    target = (b, b, p, q, h)
    values = {(0,) * 5: Counter({0: 1})}
    for i, step, odd in slots(b, p, q):
        for weight in (2, 1) if i else (-1, -2):
            nxt = defaultdict(Counter)
            for key, poly in values.items():
                cap = min((a - x) // z for a, x, z in zip(target, key, step) if z)
                for r in range(min(cap, 1 if odd else cap) + 1):
                    dest = tuple(x + r * z for x, z in zip(key, step))
                    for degree, mult in poly.items():
                        nxt[dest][degree + (weight + i) * r] += mult
            values = nxt
    return values[target]


@cache
def ce_bound(b, u, h):
    # Twice (number with first index + half maximal principal weight).
    if h < 0:
        return -100
    target = (b, b, u, u, h)
    values = {(0,) * 5: 0}
    for i, step, odd in slots(b, u, u):
        nxt = {}
        for key, deg in values.items():
            cap = min((a - x) // z for a, x, z in zip(target, key, step) if z)
            for r in range(min(cap, 8 if odd else cap) + 1):
                dest = tuple(x + r * z for x, z in zip(key, step))
                weight = sum((2, 1, 1, 0, 0, -1, -1, -2)[:r]) if odd else 2 * r
                nxt[dest] = max(nxt.get(dest, -100), deg + 2 * i * r + weight)
        values = nxt
    return values[target] // 2 - 1


def colour_identity():
    # Independent principal weight characters using the harmonic tensor model.
    polys = []
    for n in range(17):
        powers = Counter(n - j - 2 * k for j in range(n + 1) for k in range(n - j + 1))
        assert sum(powers.values()) == comb(n + 2, 2)
        polys.append(powers)

    def tensor(i, j):
        result = Counter()
        if min(i, j) >= 0:
            for x, r in polys[i].items():
                for y, s in polys[j].items():
                    result[x + y] += r * s
        return result

    cases = 0
    for i in range(17):
        for j in range(17 - i):
            c = tensor(i, j)
            c.subtract(tensor(i - 1, j - 1))
            for d in range(i + j + 1):
                euler = c[d] - c[d + 1] - c[d + 2] + c[d + 3]
                assert euler == int(d >= max(i, j)) - int(d < min(i, j))
                cases += 1
    print("principal Euler coefficients checked:", cases)


def shifts():
    result = {}
    for b, u, top in ((8, 0, 2), (7, 1, 3), (6, 2, 3)):
        raw = []
        spin = []
        for h in range(top + 1):
            x = character(b, u, u, h)
            y = character(b, u + 1, u - 1, h) if u else Counter()
            assert not (y - x)
            raw.append(max(x))
            spin.append(max(x - y))
        print("b,u; linear shifts, all / spin zero:", b, u, raw, spin)
        assert spin == {8: [28, 25, 23], 7: [30, 27, 25, 22], 6: [32, 29, 27, 24]}[b]
        for h in range(1, top + 1):
            total = max(
                spin[h - j] - cost for j, cost in enumerate((0, 1, 3)) if j <= h
            )
            # Arrows into row zero from rows one and two respectively.
            incoming = max(ce_bound(b, u, h - 2), 2 * (b + u) - 3 if h >= 3 else -100)
            assert total > incoming
            block = maxima(b, u, h, "L")[0] + 2
            # H terms have shifts at most P+3 = 19, even with the cone shift.
            result[b, h] = total, incoming, max(block, 19)
            print(
                "b,h; total, incoming, block cone:",
                b,
                h,
                total,
                incoming if h >= 2 else "-",
                max(block, 19),
            )
    assert [
        result[b, h][0]
        for b, h in ((8, 1), (8, 2), (7, 1), (7, 2), (7, 3), (6, 2), (6, 3))
    ] == [27, 25, 29, 27, 24, 29, 26]
    assert result[7, 2][1] == 21
    for k in range(11, 25):
        for b, h, opposite in ((8, 2, False), (8, 1, True), (7, 2, True)):
            assert result[b, h][int(opposite)] <= k + b + 6
        for b, h in ((8, 1), (8, 2), (7, 2), (7, 3)):
            assert result[b, h][2] <= k + b + 6
        if k >= 13:
            assert result[8, 1][0] <= k + 14
        if k >= 14:
            assert result[7, 2][0] <= k + 13
        if k >= 17:
            for b, h in ((7, 1), (7, 2), (7, 3), (6, 2), (6, 3)):
                assert max(result[b, h]) <= k + b + 6


def undressed():
    # O_1 has (6,6,6) at length nine.  Its central exponent here is k-6 or k-8.
    high = [max(character(6, 0, 0, h)) for h in range(3)]
    assert high == [22, 19, 17]
    top = max(high[2], high[1] - 1, high[0] - 3, ce_bound(6, 0, 0))
    block = max(maxima(6, 0, h, "L")[0] + 2 for h in (1, 2))
    assert top == 19 and block == 16
    print(
        "undressed; source surjection, block bound, minimum first charge:",
        top,
        block,
        top - 4,
    )


def sources():
    table = series()
    for k in range(11, 25):
        rows = list(odd_basis(k))
        assert len(set(rows)) == len(rows) == 125
        assert min(y[3][0] for y in rows) == k - 2
        assert Counter((m, sum(w)) for m, w, _, _ in rows) == {
            (m, r): n for (h, m, r), n in table.items() if h == 3
        }
        assert sum(m > 0 and sum(w) < 2 for m, w, _, _ in rows) == 34
        assert [r for r in rows if r[0] > 0 and sum(r[1]) >= 2] == [
            (1, (2, 0, 0), (0, 0, 0), (k, 0, 0, 0, 0, 0, 0))
        ]
        if k < 13:
            continue
        a, b, c = (molien(k + 10, r)[3] for r in range(3))
        wall, small, trace = diagonal_defect(k + 10)
        assert a + b == 2 * wall[3] and (small[3], trace[3]) == (910, 4)
        assert (a, b, c) == (21200 + 760 * (k - 24), 0, (-1, 3, -2)[k % 3])
        first = (a + 3 * b + 2 * c) // 6 - 914 + 125
        if k in (13, 14, 17, 24):
            print(
                "k; source E1,E2,E3 (dash if undecided):",
                k,
                first,
                first - 34 if k >= 14 else "-",
                first - 35 if k >= 17 else "-",
            )


def run():
    colour_identity()
    shifts()
    undressed()
    sources()


if __name__ == "__main__":
    run()
