"""Independent formal-series, alternant and cofactor review. No producer imports."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from math import factorial, prod
from pathlib import Path
import hashlib
import json

HERE = Path(__file__).resolve().parent


def times(a, b, r):
    out = Counter()
    for (i, j), v in a.items():
        for (k, ell), w in b.items():
            if i + k <= r:
                out[i + k, j + ell] += v * w
    return {k: v for k, v in out.items() if v}


def series(c, d, row, cols):
    r, w = row
    m = d + c - 1 - r - w
    excess = 2 * r - c - w
    assert min(w, excess, m) >= 0
    p = {(0, 0): 1}
    for factor, count in [
        ({(0, 0): 1, (1, 0): 2}, excess),
        ({(0, 0): 1, (1, 0): 1}, m),
        ({(0, 1): 1, (1, 0): -1, (2, 0): -Q(2, 3)}, w),
    ]:
        for _ in range(count):
            p = times(p, factor, r)
    return [Q(p.get((r - s, i), 0)) for s, i in cols]


def exterior(rows):
    # Wedging columns, including each insertion sign. No pivot selection.
    current = {0: Q(1)}
    for col in zip(*rows):
        nxt = Counter()
        for bits, x in current.items():
            for i, y in enumerate(col):
                if y and not (bits >> i) & 1:
                    nxt[bits | 1 << i] += (-1) ** ((bits >> i).bit_count()) * x * y
        current = nxt
    return current[(1 << len(rows)) - 1]


def multidegrees(n, k):
    if not k:
        if not n:
            yield ()
        return
    for x in range(n + 1):
        for q in multidegrees(n - x, k - 1):
            yield (x,) + q


def signs(weight):
    for h in permutations(range(len(weight))):
        sign = (-1) ** sum(i > j for k, i in enumerate(h) for j in h[k + 1 :])
        a = tuple(w - i + j for i, (w, j) in enumerate(zip(weight, h)))
        if all(i >= 0 for i in a):
            yield a, sign


@cache
def multiplicity(ell, k, upper, b):
    # Sym^k Sym^ell on the direct sum of a 3-space and a b-space.
    # Its monomial weights are unordered multisets, with repetitions.
    def weights(s):
        cap = tuple(s)
        objects = [
            u for u in multidegrees(ell, len(s)) if all(i <= j for i, j in zip(u, s))
        ]

        def count(h, left, start):
            if not h:
                return int(not any(left))
            if h == 1:
                return int(
                    tuple(left) >= objects[start] if start < len(objects) else False
                )
            n = 0
            for pos in range(start, len(objects)):
                x = objects[pos]
                if all(i <= j for i, j in zip(x, left)):
                    n += count(h - 1, tuple(i - j for i, j in zip(left, x)), pos)
            return n

        assert sum(cap) == ell * k
        return count(k, cap, 0)

    return sum(
        i * j * weights(u + v) for u, i in signs(upper) for v, j in signs((2,) * b)
    )


def lower():
    # Entry (ell,k,b,top complements for the first three rows).
    tests = [
        [(0, 0, 0, [(0, 0, 0)])],
        [(4, 1, 1, [(2, 0, 0)])],
        [(4, 1, 0, [(4, 0, 0)]), (4, 2, 2, [(4, 0, 0), (2, 2, 0)])],
        [
            (4, 2, 1, [(6, 0, 0), (4, 2, 0)]),
            (4, 3, 3, [(6, 0, 0), (4, 2, 0), (2, 2, 2)]),
            (6, 1, 1, [(4, 0, 0)]),
        ],
    ]
    result = []
    for items in tests:
        rows = []
        for ell, k, b, terms in items:
            values = [multiplicity(ell, k, t, b) for t in terms]
            assert min(values) > 0
            rows.append(values)
        print("separate-plane tests", len(result), rows)
        result.append(sum(map(sum, rows)))
    assert result == [1, 1, 3, 8]
    return result


def detpair(r):
    # Direct Leibniz expansion of the two equal determinant powers.
    basic = {}
    for h in permutations(range(3)):
        a = tuple(int(j == v) for v in h for j in range(3))
        basic[a] = (-1) ** sum(i > j for k, i in enumerate(h) for j in h[k + 1 :])
    mon = {(0,) * 9: 1}
    for _ in range(r):
        nxt = Counter()
        for u, i in mon.items():
            for v, j in basic.items():
                nxt[tuple(x + y for x, y in zip(u, v))] += i * j
        mon = nxt
    ans = sum(i * i * prod(map(factorial, u)) for u, i in mon.items())
    # At an even remaining grade also check the Gaussian with auxiliary form I.
    if r in (2, 4):
        value = sum(
            i * prod(Q(factorial(n), factorial(n // 2) * (-2) ** (n // 2)) for n in u)
            for u, i in mon.items()
            if all(n % 2 == 0 for n in u)
        )
        value *= Q(-1, 4) ** (r // 2) / (4 * ans)
        assert value == Q(1, {2: 384, 4: 184320}[r])
        print("constant ordered test", r, value)
    return ans


def review(record, lo, even, dd):
    n, p, R = record["N"], record["p"], record["order"]
    c = n - p - 2
    d = 2 * p - n
    assert (record["c"], record["d"], record["j"]) == (c, d, 6 * p)
    assert record["source_weight"] == [p - R, p - R, R, R, R]
    assert record["source_length"] == 2 * p + R - 1
    rows = [
        (r, w)
        for r in range(1, R + 1)
        for w in range(r + 1)
        if 3 * r + 6 + p - r - 3 - w > n and r + w <= p - 3
    ]
    cols = [
        (s, i)
        for s in range(R + 1)
        for i in range(s + 1)
        if s % 2 == 0 and s >= 2 * i and s + i <= p - 3
    ]
    assert rows == list(map(tuple, record["rows"])) and cols == list(
        map(tuple, record["columns"])
    )
    matrix = [series(c, d, k, cols) for k in rows]
    assert matrix == [list(map(Q, k)) for k in record["entries"]]
    # Derive the subset from the smallest d of the family.
    choices = [k for k in rows if sum(k) <= lo + c - 1 and not (c == 9 and k == (7, 0))]
    info = record["minor"]
    assert (
        len(choices) == len(cols) == record["full_rank"] == 1 + record["positive_rank"]
    )
    assert choices == list(map(tuple, info["rows"])) and info["origin"] == lo
    bound = sum(r - w for r, w in choices) - sum(s - i for s, i in cols)
    assert info["degree"] == bound
    diffs = list(map(Q, info["forward_differences"]))
    assert (
        len(diffs) == bound + 1 and diffs[0] and min(x * diffs[0] for x in diffs) >= 0
    )
    for x in range(bound + 3):
        y = exterior([series(c, lo + x, k, cols) for k in choices])
        assert y == diffs[0]
        diffs = [i + j for i, j in zip(diffs, diffs[1:] + [0])]
    block = [matrix[rows.index(q)] for q in choices]
    det = exterior(block)
    assert det == Q(record["determinant"]) and det
    # Cofactors for the pure column. Reverse all native multipliers.
    test = [Q() for _ in cols]
    first = None
    assert len(record["chain"]) == len(block)
    for i, term in enumerate(record["chain"]):
        r, w = choices[i]
        m = p - r - w - 3
        assert (term["r"], term["w"], term["m"], term["hbar"]) == (r, w, m, R - r)
        cofactor = (-1) ** i * exterior(
            [row[1:] for j, row in enumerate(block) if i != j]
        )
        f = 2**m * dd[r] / Q(factorial(w) * factorial(m))
        native = Q(term["native"])
        assert native * f == cofactor / det == Q(term["divided"])
        if r == R and native and first is None:
            first = native
        test = [a + b * native * f for a, b in zip(test, block[i])]
    assert test == [1] + [0] * (len(cols) - 1)
    assert Q(record["first_top_coefficient"]) == first
    assert Q(record["unit_first_top_differential"]) * first == -Q(1, 4)
    assert record["differential"] == "-1/4" and record["pure_pairing"] == "1/4"
    e = 2 * (R - 1) - c
    even_counts = record["earlier_even"]
    assert [a["upper"] for a in even_counts["defects"]] == even[: e + 1]
    assert [a["ordered_lower"] for a in even_counts["defects"]] == even[: e + 1]
    assert record["earlier_odd"] == {53: [39], 62: [], 73: [56, 53]}[n]
    print(
        n,
        p,
        "det",
        det,
        "series entries",
        len(rows) * len(cols),
        "earlier even rank",
        sum(even[: e + 1]),
        "cofactors",
        len(block),
    )


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    path = HERE / "tests.json"
    for f in [Path(__file__), path]:
        print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name)
    counts = lower()
    dd = {r: detpair(r) for r in range(1, 8)}
    print("native determinant pairings", dd)
    records = json.loads(path.read_bytes())
    assert [(r["N"], r["p"], r["order"]) for r in records] == [
        (53, 45, 5),
        (62, 53, 5),
        (73, 62, 7),
    ]
    for r, a in zip(records, [1, 3, 3], strict=True):
        review(r, a, counts, dd)
    print("ALTERNANTS, SERIES AND WEDGE PRODUCTS PASSED")


if __name__ == "__main__":
    main()
