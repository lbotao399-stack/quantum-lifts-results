"""Remove translations in the index and bound the two opposite-statistics sectors."""

from fractions import Fraction

from census import clear
from leigh import derivative
from ordered18 import apply, first, interval, matrices, spaces, stacked
from products18 import closed
from traces18 import WIDTH, echelon, integral, modulo, rank
from twined import PHASES, signed


def reduced_index(sign):
    pieces = []
    for level, spin in ((18, 0), (15, 1), (12, 0)):
        weights = [0, 0, 0]
        for (_, _, ph), x in signed(4, sign, False, level, spin).items():
            weights[(ph[1] - ph[2]) % 3] += x
        assert weights[1] == weights[2]
        pieces.append((weights[0], sum(weights[1:])))
    result = [a - b + c for a, b, c in zip(*pieces, strict=True)]
    assert result == ([160, 306] if sign == -1 else [-158, -342])
    print("C", sign, "index at (18,0), (15,1/2), (12,0)", pieces, "reduced", result)
    return result


def derivative_columns(u, grade, p, finite, depth):
    d = 9 - 3 * p
    parents = closed(d, p, p - 1, grade - p, u.ph, finite, depth)
    return [integral(u.proj(derivative(v, 2))) for v in parents]


def survives(rows, p, columns, n):
    # Compare at two colour parameters in the basis with the trace powers.
    if p == 3 or not rows[p + 1][1].n or not columns:
        return
    m = matrices(rows, n)
    u = rows[p][0]
    t = rows[p + 1][1]
    base = echelon(t.spin + [integral(a) for a, b in m[p + 1]])
    for col in columns:
        weighted = {i: Fraction(4, n) ** len(u.v[i]) * x for i, x in col.items()}
        assert not modulo(base, [integral(apply(m[p], weighted, 1))])


def translations(data, grade, finite, classical, incoming, outgoing):
    """Ranks of translated subspaces in the tree and first cohomologies."""
    rows, m = data[grade]
    low, inc = data[grade - 1]
    counts = [0, 0]
    for p, (u, _) in enumerate(rows):
        if not p or not classical[p]:
            continue
        base = u.constraints(finite) + [integral(a) for a, b in inc[p]]
        start = echelon(base)
        more = list(base)
        if incoming[p - 1]:
            _, kernel, _ = stacked(low, inc, p - 1, p - 1, finite, carry="all")
            for z in kernel:
                x = {i % WIDTH: v for i, v in z.items()}
                more.append(integral(apply(inc[p - 1], x, 1)))
        after = echelon(more)
        assert len(after) == len(start) + incoming[p - 1]
        v = derivative_columns(u, grade, p, finite, 0)
        counts[0] += rank(modulo(start, v))
        if grade == 8:
            # The parent has only scalars and first ghost jets.
            assert all(not apply(m[p], col, 1) for col in v)
        elif finite:
            assert not (outgoing + [0])[p]
        else:
            v = derivative_columns(u, grade, p, False, 1)
            # No possible second hit on the displayed nonzero derivative classes.
            assert not modulo(start, v) or p >= 2 or not rows[3][1].n
            for n in (4, 5):
                survives(rows, p, v, n)
        counts[1] += rank(modulo(after, v))
    return counts


def one(sign, ph):
    data = {}
    for g in range(2, 9):
        rows = spaces(sign, ph, g)
        data[g] = rows, matrices(rows)
    result = []
    for finite in (False, True):
        dims = [[], [], []]
        prev = [0] * 4
        earlier = [0] * 3
        last = 0
        trans = None
        for g in range(2, 10):
            if g == 9:
                sizes = [v.fin if finite else v.n for _, v in data[8][0]]
                r, cur = [0] * 4, [0] * 3
            else:
                rows, m = data[g]
                sizes = [v.fin if finite else v.n for v, _ in rows]
                r, cur = first(rows, m, finite)
            h = [n - a - b for n, a, b in zip(sizes, prev, r, strict=True)]
            k = [n - a - b for n, a, b in zip(h, [0] + earlier, cur + [0], strict=True)]
            assert min(h + k) >= 0
            if g < 5:
                assert not any(h)
            if g == 5:
                assert h[0] == h[2] == h[3] == 0
            if g == 6:
                assert h[3] == 0
            extra = 0
            if g in (7, 8):
                extra = interval(rows, m, 0, 3, finite) - sum(r) - sum(cur)
                assert extra >= 0
                if g == 8 or finite:
                    assert not extra
                else:
                    assert extra == interval(rows, m, 0, 2, finite) - sum(r[:3]) - sum(
                        cur[:2]
                    )
            # For g=6 the full rank with the direct term is verified in census.
            if g >= 5:
                dims[0].append(sum(h))
                dims[1].append(sum(k))
                dims[2].append(sum(k) - extra - last)
            if (sign, finite, g) in ((-1, False, 7), (1, True, 6), (1, False, 8)):
                trans = translations(data, g, finite, h, earlier, cur)
                if g == 8 and last:
                    # The extra incoming image lands at p=2. Here every
                    # translation at p=2 is already a first image or exact.
                    u = rows[2][0]
                    v = derivative_columns(u, g, 2, False, 0)
                    _, _, pivots = stacked(*data[7], 1, 2, False)
                    assert not modulo(
                        pivots, [{i + 2 * WIDTH: x for i, x in a.items()} for a in v]
                    )
            prev, earlier, last = r, cur, extra
        for page in dims:
            assert page[0] - page[1] + page[2] - page[3] + page[4] == sum(
                v
                for (_, _, f), v in signed(4 if finite else 9, sign).items()
                if f == ph
            )
        if trans is None:
            assert sign == -1 and finite
            trans = [0, 0]
        print(
            "C",
            sign,
            ph,
            "finite" if finite else "universal",
            dims,
            "translations",
            trans,
            flush=True,
        )
        result.append((dims, trans))
    clear()
    return result


EXPECTED = {
    (-1, False): (
        [[0, 57, 259, 686, 343], [0, 57, 186, 578, 308], [0, 57, 166, 558, 308]],
        [23, 11],
    ),
    (-1, True): (
        [[0, 57, 707, 472, 214], [0, 57, 547, 291, 193], [0, 57, 547, 291, 193]],
        [0, 0],
    ),
    (1, False): (
        [[1, 32, 263, 489, 849], [1, 31, 248, 283, 657], [1, 31, 247, 282, 657]],
        [31, 30],
    ),
    (1, True): (
        [[1, 63, 300, 965, 375], [1, 57, 250, 643, 97], [1, 57, 250, 643, 97]],
        [20, 20],
    ),
}


def bounds(sign):
    signed_counts = reduced_index(sign)
    sectors = [one(sign, ph) for ph in PHASES]
    limits = [[abs(x)] * 3 for x in signed_counts]
    for f in (0, 1):
        totals = [[0] * 5 for _ in range(3)]
        descendants = [0, 0]
        pos = {(-1, 0): 2, (-1, 1): 4, (1, 0): 3, (1, 1): 1}[sign, f]
        for j, (mult, pair) in enumerate(zip((1, 1, 1, 6), sectors, strict=True)):
            dims, trans = pair[f]
            for k, row in enumerate(dims):
                for m, x in enumerate(row):
                    totals[k][m] += mult * x
                limits[int(j == 3)][k] -= mult * (row[pos] - trans[min(k, 1)])
            for k, x in enumerate(trans):
                descendants[k] += mult * x
        assert (totals, descendants) == EXPECTED[sign, f]
    answer = [sum(max(0, v) for v in group) for group in zip(*limits, strict=True)]
    print("C", sign, "neutral, charged gaps", limits, "lower bounds", answer)
    return answer


def main():
    assert bounds(-1) == [16, 98, 118]
    assert bounds(1) == [24, 210, 211]


if __name__ == "__main__":
    main()
