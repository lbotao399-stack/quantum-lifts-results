"""Rational component comparison on the entire active alphabet of the witness."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product
from math import factorial


def sign(n):
    return (-1) ** n


def inversions(w):
    return sum(u > v for i, u in enumerate(w) for v in w[i + 1 :])


def mixed(u):
    return tuple(x for x in u if x < 3), tuple(x for x in u if x >= 3)


def physical(theta, dots):
    return (dots.count(3), dots.count(4), tuple(sorted(theta)))


def norm(letter):
    return factorial(letter[0]) * factorial(letter[1])


def theta_terms(inputs):
    # Expand the ordered edge differences without any strip projections.
    n = len(inputs)
    parts = set((j, x) for j, v in enumerate(inputs) for x in v)
    left = sum(map(len, inputs)) + sum(
        (len(v) + 1) * len(w) for j, v in enumerate(inputs) for w in inputs[j + 1 :]
    )
    for bits in product((0, 1), repeat=3 * (n - 1)):
        w = tuple((j // 3 + b, j % 3) for j, b in enumerate(bits))
        if len(set(w)) != len(w) or not set(w) <= parts:
            continue
        rest = tuple(sorted(parts - set(w)))
        assert all(j in (0, n - 1) for j, x in rest)
        u = tuple(x for j, x in rest if j == 0)
        v = tuple(x for j, x in rest if j == n - 1)
        yield (
            sign(left + sum(bits) + inversions(w + rest) + (len(u) + 1) * len(v)),
            u,
            v,
        )


def omega(n):
    for bits in product((0, 1), repeat=n):
        yield sign(sum(bits)), tuple(3 + x for x in bits), tuple(4 - x for x in bits)


def native(blocks):
    n = len(blocks) - 1
    ans = Counter()
    orders = [(0, 1)] if n == 1 else permutations(range(3))
    for order in orders:
        theta, dots = zip(*(mixed(blocks[i]) for i in order))
        for c, x, y in theta_terms(theta):
            # Volume of the Q1 triangle is 1/2. Its barycentric moments
            # are integral_0^1 ds integral_0^s r dr and integral_0^1 s^2 ds.
            # The three-input path still has labelled reversals.
            if n == 1 and any(dots):
                assert len(sum(dots, ())) == 1
                d = sum(dots, ())
                r = 2 * Q(1, 2) * Q(1, 3)
                s = 2 * Q(1, 3)
                if dots[0]:
                    r, s = 1 - r, 1 - s
                out = [(r, d, ()), (s, (), d)]
            elif n == 1:
                out = [(Q(1), (), ())]
            else:
                volume = Q(1, 2) * Q(1, 2) * (Q(1, 2) - Q(1, 3))
                out = [(-4 * volume * sign(inversions(order)) / 2, (), ())]
                assert not any(dots)
            for coeff, f, g in out:
                for h, d, e in omega(n):
                    a = physical(x, d + f)
                    b = physical(y, e + g)
                    ans[order, a, b] += c * h * coeff * norm(a) * norm(b)
    return {k: v for k, v in ans.items() if v}


def component(blocks):
    # Each slot is a pair (Taylor species, auxiliary coefficient ID).
    # Move the xi variables of each polarized jet first, and all
    # auxiliary odd coefficients to the front in their declared order.
    e = h = 0
    labs = []
    letters = []
    for raw in blocks:
        theta, dots = mixed(tuple(x for x, j in raw))
        e += inversions(theta) + len(dots) * (len(dots) - 1) // 2
        e += sum(
            x >= 3 and y < 3 for i, (x, j) in enumerate(raw) for y, k in raw[i + 1 :]
        )
        e += h * len(dots)
        h += 1 + len(theta)
        labs.extend(j for x, j in raw if x >= 3)
        letters.append(physical(theta, dots))
    return sign(e + inversions(labs)), letters


def averages(blocks):
    for perms in product(*(permutations(range(len(b))) for b in blocks)):
        slots = tuple(blocks[i][j] for i, p in enumerate(perms) for j in p)
        v = Q(1)
        for p in perms:
            v *= Q(sign(inversions(p)), factorial(len(p)))
        yield v, slots


def strips(raw):
    bs = tuple(
        tuple((x, 2 * i + j) for j, x in enumerate(t)) for i, t in enumerate(raw)
    )
    source, _ = component(bs)
    source *= sign(sum(x >= 3 for t in raw for x in t))
    ans = Counter()
    n = len(bs) - 1
    spare = int(n == 1 and len(bs[0]) == 2)
    orders = list(permutations(range(n + 1))) if spare or n == 2 else [(0, 1)]
    for order in orders:
        for h, w in averages([bs[i] for i in order]):
            val = source * h * sign(inversions(order)) / len(orders)
            for i in range(n):
                l = tuple(x for x, j in w[spare + 3 * i : spare + 3 * i + 3])
                if set(l) != {0, 1, 2}:
                    val = 0
                    break
                val *= sign(inversions(l))
            if not val:
                continue
            for v, d, e in omega(n):
                a = tuple((x, 10 + 2 * i) for i, x in enumerate(d))
                b = tuple((x, 11 + 2 * i) for i, x in enumerate(e))
                if spare:
                    b = (w[0],) + b
                c, (x, y) = component((a, b))
                g = val * c * v * norm(x) * norm(y)
                if n == 2:
                    ans[order, x, y] -= g
                elif not spare:
                    ans[order, x, y] += g
                else:
                    for swap, factor in [(0, Q(-4, 3)), (1, Q(-8, 3))]:
                        if order[0] ^ swap:
                            r = sign((len(x[2]) + 1) * (len(y[2]) + 1))
                            ans[(0, 1), y, x] += r * g * factor
                        else:
                            ans[(0, 1), x, y] += g * factor
    return {k: v for k, v in ans.items() if v}


def main():
    single = [(i,) for i in range(5)]
    pair = [
        (i, j)
        for i, j in combinations_with_replacement(range(5), 2)
        if i != j or i >= 3
    ]
    for data in [(single, pair), (pair, pair), (pair, pair, pair)]:
        count = active = entries = 0
        for b in product(*data):
            N = native(b)
            R = strips(b)
            assert N == R, (b, N, R)
            count += 1
            active += bool(N)
            entries += len(N)
        print(
            "block sizes",
            tuple(len(x[0]) for x in data),
            "inputs",
            count,
            "active",
            active,
            "labelled entries",
            entries,
        )


if __name__ == "__main__":
    main()
