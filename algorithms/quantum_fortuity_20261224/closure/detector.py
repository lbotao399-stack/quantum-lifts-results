"""A four-contraction dual. Compute its two-loop value along both paths."""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod

from cartesian import MASKS, PHASES, clean, eps, inputs, lin, q0, sign, source


def indices(mask):
    return tuple(i for i in range(3) if mask >> i & 1)


@cache
def incidence(masks):
    # Expand all differences. Entries label the chosen endpoints of one flavour on one edge.
    n = len(masks) - 1
    slots = [(k, i) for k, h in enumerate(masks) for i in indices(h)]
    lhs = (-1) ** (
        len(slots)
        + sum(
            (x.bit_count() + 1) * y.bit_count()
            for i, x in enumerate(masks)
            for y in masks[i + 1 :]
        )
    )
    terms = Counter()
    for steps in product(range(2), repeat=3 * n):
        chosen = [(j // 3 + d, j % 3) for j, d in enumerate(steps)]
        if len(set(chosen)) < 3 * n or not set(chosen) <= set(slots):
            continue
        rest = sorted(set(slots) - set(chosen))
        if any(k not in (0, n) for k, i in rest):
            continue
        p, q = (sum(1 << i for k, i in rest if k == end) for end in (0, n))
        terms[p, q] += (
            lhs
            * sign(chosen + rest)
            * (-1) ** (sum(steps) + (1 + p.bit_count()) * q.bit_count())
        )
    return clean(terms)


@cache
def paths3(a, b, c):
    out = Counter()
    for d, e, i, j in product(range(3), repeat=4):
        out[d, e] += eps(a, i, d) * eps(b, i, j) * eps(c, j, e)
    return clean(out)


@cache
def double_ghost(w):
    """Three times Q2 on the double-plus, double-minus ghosts."""
    out = Counter()
    for v in permutations(w):
        h = tuple(MASKS[z // 3] for z in v)
        t = incidence(h).get((0, 0), 0)
        if not t:
            continue
        s = prod(PHASES[z // 3] for z in v) * sign(tuple(z for z in v if z >= 12))
        for (i, j), value in paths3(*(z % 3 for z in v)).items():
            # -1/12 per labelled path times the divided factorials 2!2!.
            out[i, j] -= s * t * value
            out[j, i] += s * t * value
    return clean(out)


def split(w):
    out = Counter()
    for (d, e), v in double_ghost(w).items():
        for i, j in combinations(range(3), 2):
            out[i, j, e] += v * eps(d, i, j)
    return clean(out)


@cache
def paths2(i, j, d, e):
    return sum(eps(i, h, d) * eps(j, h, e) for h in range(3))


def square(w):
    """Three times Q1^2 in the two first-plus ghosts and second-minus ghost."""
    out = Counter()
    fac = prod(PHASES[x // 3] for x in w)
    for a, b, c in [(w[0], w[1], w[2]), (w[0], w[2], w[1]), (w[1], w[2], w[0])]:
        s = fac * sign(tuple(x for x in (a, b, c) if x >= 12))
        x, y, z = (MASKS[h // 3] for h in (a, b, c))
        for (p, q), v in incidence((x, y)).items():
            for reverse in (False, True):
                if q if reverse else p:
                    continue
                carrier = p if reverse else q
                sigma = incidence((carrier, z)).get((0, 0), 0)
                if not sigma:
                    continue
                for g, h in product(range(3), repeat=2):
                    first = (
                        (-1) ** carrier.bit_count() * paths2(a % 3, b % 3, h, g)
                        if reverse
                        else paths2(a % 3, b % 3, g, h)
                    )
                    if not first:
                        continue
                    for k, e in product(range(3), repeat=2):
                        if k == g:
                            continue
                        # Two moments 1/3,2/3 times 2! and the common denominator 3.
                        second = 2 * paths2(h, c % 3, k, e) + 4 * paths2(h, c % 3, e, k)
                        # Pass the first ghost and put the plus ghosts in colour order.
                        out[min(g, k), max(g, k), e] -= (
                            s * v * sigma * first * second * (-1) ** (k < g)
                        )
    return clean(out)


def eligible(w):
    return all(sum(int(MASKS[x // 3] >> j & 1) for x in w) == 2 for j in range(3))


def contractions():
    """Slot order is (plus ghost, minus ghost, phi_i, psi_i, phi_j, psi_j)."""
    out = Counter()
    for pairs, v in [
        (((0, 2), (1, 3), (4, 5)), 7),
        (((0, 2), (1, 4), (3, 5)), 3),
        (((0, 2), (1, 5), (3, 4)), 6),
        (((0, 3), (1, 5), (2, 4)), 3),
    ]:
        for cc in product(range(3), repeat=3):
            cols = {i: j for pair, j in zip(pairs, cc) for i in pair}
            d, e, a, b, c, f = (cols[z] for z in range(6))
            if d == e:
                continue
            for k, h in product(range(3), repeat=2):
                x, y, z, t = 3 * k + a, 3 * k + 12 + b, 3 * h + c, 3 * h + 12 + f
                if y != t:
                    out[d, e, tuple(sorted([x, y, z, t]))] += (
                        v * (-1) ** (y > t) * (1 + (x == z))
                    )
    return clean(out)


def primitives():
    raw = set()
    for seq in inputs(0, False):
        for colours in product(range(3), repeat=6):
            u = tuple(sorted(3 * j + c for j, c in zip(seq, colours)))
            odd = [x for x in u if x >= 12]
            if len(set(odd)) == len(odd):
                raw.add(u)
    return sorted(raw)


def check():
    primary, basis, dual = source()
    assert not lin(primary, q0)
    assert sum(v * dual.get(k, 0) for k, v in primary.items()) == -30
    count = 0
    for w in combinations_with_replacement(range(21), 3):
        if len(set(x for x in w if x >= 12)) != sum(x >= 12 for x in w):
            continue
        if not eligible(w):
            continue
        assert split(w) == {k: -v for k, v in square(w).items()}
        count += 1
    assert count == 108
    test = contractions()

    def value(w):
        val = 0
        for tri in combinations(range(7), 3):
            used = tuple(w[i] for i in tri)
            if not eligible(used):
                continue
            rest = tuple(t for i, t in enumerate(w) if i not in tri)
            if any(9 <= t < 12 for t in rest):
                continue
            s = sign(tuple(k for k in used + rest if k >= 12))
            for (d, e), v in double_ghost(used).items():
                val += s * v * test.get((d, e, rest), 0)
        return val

    probe = {k: value(k) for k in basis}
    raw = primitives()
    assert len(raw) == 2808
    for u in raw:
        assert sum(v * dual.get(k, 0) for k, v in q0(u).items()) == 0
        assert sum(v * probe[k] for k, v in q0(u).items()) == 0
    assert len(clean(probe)) == 1206
    assert sum(v * probe[k] for k, v in primary.items()) == -3 * 28800
    print(
        "Threshold terms, dual, incoming monomials, split versus square triples",
        len(primary),
        -30,
        len(raw),
        count,
    )
    print(
        "Nonzero coefficients of the new dual, value on Q2, value via Q1 squared",
        len(clean(probe)),
        -28800,
        28800,
    )


if __name__ == "__main__":
    check()
