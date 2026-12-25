"""Test the stripped Ward identity on independent colour and flavour contractions."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod
from random import Random


def sign(a):
    return (-1) ** sum(x > y for i, x in enumerate(a) for y in a[i + 1 :])


def determinant(p, rows, cols):
    """Formal minors in p by p auxiliary variables."""
    assert len(rows) == len(cols)
    terms = {}
    for g in permutations(cols):
        a = [0] * (p * p)
        for i, j in zip(rows, g, strict=True):
            a[p * i + j] = 1
        terms[tuple(a)] = sign(g)
    return terms


def multiply(f, g):
    t = Counter()
    for a, x in f.items():
        for b, y in g.items():
            t[tuple(i + j for i, j in zip(a, b, strict=True))] += x * y
    return {k: v for k, v in t.items() if v}


@cache
def colours(n, p):
    d = determinant(p, range(p), range(p))
    c = {(0,) * (p * p): 1}
    for _ in range(n):
        c = multiply(c, d)
    return {u: x * prod(factorial(i) for i in u) for u, x in c.items()}


def flavour(n, p, left, right):
    """Reorder from field-major to flavour-major, then take the minors."""
    pol = {(0,) * (p * p): 1}
    s = sign(sum(left, ())) * sign(sum(right, ()))
    for f in range(2 * n):
        i = tuple(j for j, w in enumerate(left) if f in w)
        j = tuple(k for k, w in enumerate(right) if f in w)
        if len(i) != len(j):
            return {}
        pol = multiply(pol, determinant(p, i, j))
    return {a: s * x for a, x in pol.items()}


def value(n, p, blocks, positions, chosen, strip=True):
    anti = tuple(i for i in range(2 * p) if i not in chosen)
    left = [blocks[i] for i in chosen]
    right = [tuple(j for j in range(2 * n) if j not in blocks[i]) for i in anti]
    s = prod(sign(blocks[i] + v) for i, v in zip(anti, right, strict=True))
    dist = [positions[i] - positions[j] for i in chosen for j in anti]
    w = colours(n, p)
    polynomial = flavour(n, p, left, right)
    result = sum(
        Fraction(s * y * w[u], prod(d**e for d, e in zip(dist, u, strict=True)))
        for u, y in polynomial.items()
        if u in w
    )
    return Fraction(result, prod(dist)) if strip else result


def direct(n, p, blocks, positions, chosen):
    """Enumerate determinant signs, colour permutations and Wick pairs literally."""
    anti = tuple(i for i in range(2 * p) if i not in chosen)
    labels = [blocks[i] for i in chosen]
    other = [tuple(j for j in range(2 * n) if j not in blocks[i]) for i in anti]
    s = prod(sign(blocks[i] + v) for i, v in zip(anti, other, strict=True))
    col = list(permutations(range(n)))

    # Fix one permutation by a common relabelling of the colours.
    def ways(rows):
        d = Counter()
        for orders in product(col, repeat=p - 1):
            allrows = (col[0],) + orders
            word = tuple(
                tuple(w[u] for w, u in zip(rows, t, strict=True))
                for t in zip(*allrows, strict=True)
            )
            d[word] += prod(sign(x) for x in allrows)
        return d

    x = ways(labels)
    y = {}
    for orders in product(col, repeat=p):
        word = tuple(
            tuple(w[u] for w, u in zip(other, t, strict=True))
            for t in zip(*orders, strict=True)
        )
        y[word] = prod(sign(i) for i in orders)

    @cache
    def one(a, b):
        return sum(
            Fraction(
                1,
                prod(
                    positions[chosen[i]] - positions[anti[j]] for i, j in enumerate(g)
                ),
            )
            for g in permutations(range(p))
            if all(a[i] == b[j] for i, j in enumerate(g))
        )

    z = sum(
        i * j * prod(one(c, d) for c, d in zip(a, b, strict=True))
        for a, i in x.items()
        for b, j in y.items()
    )
    return s * factorial(n) * z


def test(n, p, rng, number):
    full = tuple(range(2 * n))
    high = full[:n]
    low = full[n:]
    positions = [i * i + 2 * i + 1 for i in range(2 * p)]
    checks = 0
    for trial in range(number):
        blocks = [high] * p + [low] * p
        if trial:
            for _ in range(4 * n * p):
                i, j = rng.sample(range(2 * p), 2)
                x, y = set(blocks[i]), set(blocks[j])
                if x == y:
                    continue
                a = rng.choice(sorted(x - y))
                b = rng.choice(sorted(y - x))
                blocks[i] = tuple(sorted((x - {a}) | {b}))
                blocks[j] = tuple(sorted((y - {b}) | {a}))
            rng.shuffle(positions)
        terms = {}
        for chosen in combinations(range(2 * p), p):
            terms[chosen] = value(n, p, blocks, positions, chosen)
            if n == 3 and p == 2:
                assert value(n, p, blocks, positions, chosen, False) == direct(
                    n, p, blocks, positions, chosen
                )
        assert any(terms.values())
        for t in combinations(range(2 * p), p - 1):
            assert sum(x for k, x in terms.items() if set(k).issuperset(t)) == 0
            checks += 1
        for t in combinations(range(2 * p), p + 1):
            assert sum(x for k, x in terms.items() if set(k).issubset(t)) == 0
            checks += 1
        if trial == 0:
            for k in range(p + 1):
                s = sum(x for w, x in terms.items() if sum(i >= p for i in w) == k)
                assert s == (-1) ** k * comb(p, k) * terms[tuple(range(p))]
            norm = prod(factorial(n + j) // factorial(j) for j in range(p))
            assert (
                sum(
                    x * colours(n, p)[u]
                    for u, x in flavour(n, p, [high] * p, [high] * p).items()
                    if u in colours(n, p)
                )
                == norm
            )
    return checks


def run():
    rng = Random(25122026)
    num = 0
    for n, p, trial in [
        (3, 1, 2),
        (3, 2, 6),
        (4, 2, 6),
        (5, 2, 5),
        (3, 3, 6),
        (4, 3, 5),
        (5, 3, 3),
        (3, 4, 2),
    ]:
        cnt = test(n, p, rng, trial)
        print(
            "Wick. Colours, pairs, polarizations, raising and lowering tests",
            n,
            p,
            trial,
            cnt,
            flush=True,
        )
        num += cnt
    print("All", num, "Ward tests passed, including the two extreme flavour blocks.")


if __name__ == "__main__":
    run()
