"""Compare both strip formulas to ordered native components over Q."""

from collections import Counter
from itertools import product, combinations_with_replacement, combinations
from fractions import Fraction as Q
from math import comb, factorial as fac
from functools import cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "g2_d2_20261219/checks"))
from components import (
    averages,
    theta_terms,
    omega,
    sign,
    component,
    physical,
    mixed,
    inversions,
    norm,
)  # noqa: E402
from flint import fmpq_mat  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


@cache
def moment(r, s, t, u):
    # (1-a)^r a^s (1-b)^t b^u
    return sum(
        2
        * sign(i + j)
        * comb(r, i)
        * comb(t, j)
        * Q(1, (s + i + 1) * (s + u + i + j + 2))
        for i in range(r + 1)
        for j in range(t + 1)
    )


def native(raw):
    ans = Counter()
    theta, dots = zip(*(mixed(t) for t in raw))
    flat = sum(dots, ())
    for f, t, u in theta_terms(theta):
        for assignment in product(range(2), repeat=len(flat)):
            i = len(dots[0])
            r = assignment[:i].count(0)
            s = assignment[i:].count(0)
            z = moment(r, s, i - r, len(flat) - i - s)
            left, right = (
                tuple(x for x, k in zip(flat, assignment) if k == j) for j in range(2)
            )
            for g, p, q in omega(1):
                a, b = physical(t, p + left), physical(u, q + right)
                ans[a, b] += f * g * z * norm(a) * norm(b)
    return {key: v for key, v in ans.items() if v}


def columns(i, j):
    return [
        (a, b, c, d)
        for a in range(i + 1)
        for b in range(i + 1 - a)
        for c in range(j + 1)
        for d in range(j + 1 - c)
        if a + b + c + d == i + j - 3
    ]


def trial(raw, opts):
    ans = {h: Counter() for h in opts}
    i, j = map(len, raw)
    blocks = tuple(
        tuple((x, 5 * q + t) for t, x in enumerate(letter))
        for q, letter in enumerate(raw)
    )
    src = component(blocks)[0] * sign(sum(x >= 3 for t in raw for x in t))
    for h, w in averages(blocks):
        for k in range(max(0, i - 3), min(i, i + j - 3) + 1):
            g = i + j - 3 - k
            tri = tuple(x for x, _ in w[k:i] + w[i + g :])
            if set(tri) != {0, 1, 2}:
                continue
            val = src * h * sign(inversions(tri))
            for p in opts:
                a, b, c, d = p
                if a + b != k:
                    continue
                first = w[:a] + w[i : i + c]
                last = w[a:k] + w[i + c : i + g]
                for e, first_dot, r in omega(1):
                    B = ((first_dot[0], 10),) + first
                    C = ((r[0], 11),) + last
                    s, (x, y) = component((B, C))
                    ans[p][x, y] += val * e * s * norm(x) * norm(y)
    return ans


def letters(n):
    return [
        u
        for u in combinations_with_replacement(range(5), n)
        if all(u.count(k) <= 1 for k in range(3))
    ]


def check_pair(i, j):
    opts = columns(i, j)
    n = i + j - 3
    tables = [set() for _ in range(n + 1)]
    complete = 0
    count = active = 0
    for raw in product(letters(i), letters(j)):
        count += 1
        m = native(raw)
        if not {0, 1, 2} <= set(sum(raw, ())):
            # Every contraction contains a full flavour triple.
            assert not m
            continue
        active += int(bool(m))
        T = trial(raw, opts)
        keys = set(m).union(*T.values())
        for x, y in sorted(keys):
            row = tuple(T[q][x, y] for q in opts) + (m.get((x, y), 0),)
            if not any(row):
                continue
            assert sum(t * weight(i, j, *key) for t, key in zip(row, opts)) == row[-1]
            tables[x[0] + x[1] + len(x[2]) - 1].add(row)
            complete += 1

    for a, entries in enumerate(tables):
        inds = [k for k, p in enumerate(opts) if p[0] + p[2] == a]
        M = fmpq_mat([[str(row[z]) for z in inds + [-1]] for row in sorted(entries)])
        U, r = M.rref()
        assert r == len(inds)
        for b, z in enumerate(inds):
            assert U[b, b] == 1
            assert str(U[b, r]) == str(weight(i, j, *opts[z]))
    print(
        "pair",
        i,
        j,
        "inputs",
        count,
        "active",
        active,
        "component equations",
        complete,
        "rank",
        len(opts),
    )
    return count, active, complete, len(opts)


def weight(i, j, a, b, c, d):
    p = i - a - b
    q = j - c - d
    assert p >= 0 and q >= 0 and p + q == 3
    f = Q(fac(i) * fac(j), fac(p) * fac(q) * fac(a) * fac(b) * fac(c) * fac(d))
    e = (a + b) * (i - 1) + a + b + c + d + a * b + a * c + b * c + b * d + c * d
    # Integrate again in barycentric coordinates, with no alternating expansion.
    z = Q(2, fac(a + b + c + d + 2)) * sum(
        comb(a, x) * comb(d, y) * fac(c + y) * fac(x + d - y) * fac(b + a - x)
        for x in range(a + 1)
        for y in range(d + 1)
    )
    return sign(e) * f * z


@cache
def ordered_differences(inputs):
    # Two ordered collections of flavour differences. Only the extremes
    # contribute undifferentiated variables from the two surviving fields.
    items = {(i, v) for i, vs in enumerate(inputs) for v in vs}
    e = sum(map(len, inputs)) + sum(
        (len(u) + 1) * len(v) for j, u in enumerate(inputs) for v in inputs[j + 1 :]
    )
    rows = []
    for bits in product((0, 1), repeat=6):
        w = tuple((j // 3 + x, j % 3) for j, x in enumerate(bits))
        if len(set(w)) < 6 or not set(w) <= items:
            continue
        side = tuple(sorted(items - set(w)))
        if any(j == 1 for j, k in side):
            continue
        u = tuple(x for j, x in side if j == 0)
        v = tuple(x for j, x in side if j == 2)
        rows.append(
            (sign(e + sum(bits) + inversions(w + side) + (len(u) + 1) * len(v)), u, v)
        )
    return rows


def direct(raw):
    out = Counter()
    for c, x, y in ordered_differences(raw):
        for h, first_dot, r in omega(2):
            u, v = physical(x, first_dot), physical(y, r)
            out[u, v] -= Q(c * h * norm(u) * norm(v), 12)
    return {k: v for k, v in out.items() if v}


def contract(raw):
    bs = tuple(
        tuple((x, t + 3 * j) for t, x in enumerate(g)) for j, g in enumerate(raw)
    )
    n = sum(map(len, raw)) - 6
    out = Counter()
    for h, w in averages(bs):
        for i in (n, n + 3):
            t = tuple(x for x, _ in w[i : i + 3])
            if set(t) != {0, 1, 2}:
                break
            h *= sign(inversions(t))
        else:
            for k in range(n + 1):
                for g, first_dot, r in omega(2):
                    a = ((first_dot[0], 10), (first_dot[1], 12)) + w[:k]
                    b = ((r[0], 11), (r[1], 13)) + w[k:n]
                    f, (u, v) = component((a, b))
                    out[u, v] += h * g * f * norm(u) * norm(v)
    return {k: v for k, v in out.items() if v}


def path_weight(i, j, k, left):
    n = i + j + k - 6
    m = (i, j, k).count(2)
    assert 0 <= left <= n <= i <= 3 and 1 <= j <= 3 and 1 <= k <= 3
    return Q(
        sign(comb(m, 2) + n * left) * comb(i, n) * comb(j, 3 - k) * comb(n, left), 12
    )


def check_paths():
    count = active = total = terms = 0
    for sizes in product(range(1, 4), repeat=3):
        n = sum(sizes) - 6
        ratios = [set() for _ in range(n + 1)]
        for raw in product(*(list(combinations(range(3), k)) for k in sizes)):
            u = direct(raw)
            if n < 0:
                assert not u
                continue
            v = contract(raw)
            count += 1
            if not u and not v:
                continue
            active += 1
            assert u.keys() == v.keys(), (sizes, raw, u, v)
            for key, c in u.items():
                a = len(key[0][2])
                assert c == v[key] * path_weight(*sizes, a)
                ratios[a].add(c / v[key])
                total += 1
        if n < 0:
            continue
        assert all(len(q) == 1 for q in ratios)
        terms += len(ratios)
        print("path", *sizes, "weights", *[str(next(iter(r))) for r in ratios])
    print(
        "triples",
        count,
        "active",
        active,
        "component equations",
        total,
        "weights",
        terms,
    )
    assert (count, active, total, terms) == (127, 61, 366, 32)


def recoupling(rows):
    factor = Q(1)
    for row, length in enumerate(rows, 1):
        u = length - 1 - row
        for v in (-3, -2):
            factor *= 1 - Q(1, v - u)
    return factor


def run():
    tests = [
        check_pair(i, j)
        for i, j in combinations_with_replacement(range(1, 5), 2)
        if i + j >= 3
    ]
    totals = tuple(map(sum, zip(*tests)))
    print("pair totals", *totals)
    assert totals == (2764, 654, 10712, 136)
    check_paths()
    assert recoupling((6, 6, 6)) == Q(14, 5)
    assert recoupling((8, 7, 7)) == Q(7, 3)
    three_pairs = fac(3) * path_weight(2, 2, 2, 0)
    assert three_pairs == -1
    assert three_pairs * 2 * 24 * recoupling((6, 6, 6)) == Q(-672, 5)
    assert three_pairs * 2 * 9 * recoupling((8, 7, 7)) == -42
    print("three pairs, G2 at 36 and SU(3) at 44: -672/5 -42")


if __name__ == "__main__":
    run()
