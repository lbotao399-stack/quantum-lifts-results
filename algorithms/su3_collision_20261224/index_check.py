"""Independent Euler characteristics from the three-colour adjoint, with and without C."""

from collections import defaultdict


def spectrum(twisted):
    # (two root coordinates, sign). In the twisted case use one torus variable.
    if twisted:
        return [(j, 0, s) for j in (-1, 0, 1) for s in (-1, 1)] + [
            (-2, 0, -1),
            (2, 0, -1),
        ]
    return [(0, 0, 1)] * 2 + [
        (x, y, 1) for x, y in ((1, 0), (0, 1), (1, 1), (-1, 0), (0, -1), (-1, -1))
    ]


def prune(d):
    return {k: v for k, v in d.items() if v}


def other_letters(twisted):
    # h=Y-theta1 gives sign -1 on letters without index 1.
    # Place single-flavour factors at the end so that completed charges can be fixed.
    q = {(0, 0, 0, 0, 0): 1}
    species = [(1, 1, 1), (0, 1, 1), (1, 1, 0), (0, 1, 0), (1, 0, 1), (0, 0, 1)]
    for a, b, c in species:
        odd = (a + b + c) % 2 == 0
        for x, y, sign in spectrum(twisted):
            d = defaultdict(int)
            for (i, j, k, u, v), coeff in q.items():
                cap = min(8 - j if b else 8, 8 - k if c else 8, 1 if odd else 8)
                for n in range(cap + 1):
                    d[i + n * a, j + n * b, k + n * c, u + n * x, v + n * y] += coeff
                    coeff *= sign * (1 if a else -1)
            q = prune(d)
        if not a and b and not c:
            q = {key: v for key, v in q.items() if key[1] == 8}
        if not a and not b and c:
            q = {key: v for key, v in q.items() if key[2] == 8}
    return {(i, x, y): v for (i, j, k, x, y), v in q.items()}


def first_scalar(twisted, highest):
    # Ordinary and twisted Weyl numerator on the initial scalar character.
    factors = [(4, 0)] if twisted else [(1, 0), (0, 1), (1, 1)]
    q = [defaultdict(int) for _ in range(highest + 1)]
    q[0][0, 0] = 1
    for x, y in factors:
        for (i, j), v in list(q[0].items()):
            q[0][i + x, j + y] -= v
    for x, y, sign in spectrum(twisted):
        for n in range(highest):
            for (i, j), v in q[n].items():
                if v:
                    q[n + 1][i + x, j + y] += v * sign
    return q


def independent(twisted, degrees):
    other = other_letters(twisted)
    scalar = first_scalar(twisted, max(degrees))
    return [
        sum(
            v * scalar[d - i].get((-x, -y), 0)
            for (i, x, y), v in other.items()
            if d >= i
        )
        for d in degrees
    ]


def run(dimensions, odds):
    levels = sorted(dimensions)
    first = [k + 10 for k in levels]
    main = independent(False, first)
    conjugate = independent(True, first)
    print("SU3 direct Weyl extraction, degrees", first)
    print("Euler with h sign:", main)
    print("Euler with h sign and charge conjugation:", conjugate)
    for k, u, v in zip(levels, main, conjugate):
        assert u == sum((-1) ** h * d for h, d in enumerate(dimensions[k]))
        assert v == (-1) ** k * sum(
            d - 2 * odds[h] for h, d in enumerate(dimensions[k])
        )


if __name__ == "__main__":
    import counts

    run(counts.run(), counts.series_by_length())
