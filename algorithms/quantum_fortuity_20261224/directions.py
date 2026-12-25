"""The four-dimensional space of limiting classes and its first obstruction."""

from collections import Counter
from fractions import Fraction
from itertools import product

from cayley import anomaly, apply, collect, difference, operator, polarization
from leigh import derivative, matrix, space, split, trace_relations


def cubic(a, h):
    # Extract the odd part under simultaneous sign reversal. Only degree three is odd.
    a, h = Fraction(a), Fraction(h)
    d = difference(operator(1 - a, h), operator(1 + a, -h))
    return {k: x / 2 for k, x in d.items()}


def linear(*terms):
    out = Counter()
    for r, col in terms:
        for k, x in col.items():
            out[k] += r * x
    return {k: x for k, x in out.items() if x}


def coefficients():
    f, g = cubic(1, 1), cubic(-1, 1)
    r = Fraction(1, 2)
    x0, x3 = cubic(1, 0), cubic(0, 1)
    x1 = linear((r, f), (r, g), (-1, x3))
    x2 = linear((r, f), (-r, g), (-1, x0))
    return x0, x1, x2, x3


def colour(col, n):
    return {k: x * Fraction(4, n) ** len(k) for k, x in col.items()}


def diagonal(col):
    # 4 times the (1,-1,0,0) evaluation minus the (1,-1,1,-1) evaluation.
    def content(word):
        return tuple(sorted(sum(word, ())))

    look = {
        content(next(iter(collect([(1, s)])))): v
        for s, v in [("XXyZ", 2), ("XxYZ", -1)]
    }
    return sum(
        (4 * 2 ** len(w) - 4 ** len(w)) * x * look.get(content(w), 0)
        for w, x in col.items()
    )


def main():
    wt = (4, 0, 1, 0)
    v = space(wt, 4)
    out = space(wt, 5)
    u = list(coefficients())
    inc = [split(w, 4, 1, 0) for w in space(wt, 3)]
    assert not trace_relations(wt, 4, 4)
    translations = [derivative({w: 1}, 1) for w in space((4, 0, 0, 0), 4)]
    doubles = [{w: 1} for w in v if len(w) == 2]
    enlarged = inc + translations + doubles
    r = [matrix(v, cols).rank() for cols in [inc, inc + u, enlarged, enlarged + u]]
    assert r == [22, 26, 60, 61]
    assert not any(map(diagonal, enlarged))
    assert list(map(diagonal, u)) == [-96, 0, 0, -96]
    assert not any(apply(x, 1, 0) for x in u)
    print(
        "Cubic limits. Incoming, with limits, with translations and all double traces, with limits",
        *r,
    )

    first = [apply(x, 0, 0) for x in u]
    last = [apply(x, 1, 1) for x in u]
    cy = difference(polarization("Y"), polarization("Z"))
    identity = linear((6, cy))
    errors = [
        first[0],
        linear((1, last[0]), (1, first[1]), (-1, identity)),
        linear((1, last[1]), (1, first[2])),
        linear((1, last[2]), (1, first[3])),
        difference(last[3], identity),
    ]
    universal = [split(w, 4, 1, 0) for w in v]
    finite = universal + trace_relations(wt, 5, 4)
    for cols, expected in [(universal, [29, 29, 32, 33]), (finite, [34, 34, 37, 37])]:
        ranks = [
            matrix(out, cols + extra).rank()
            for extra in [[], errors, first[1:], first[1:] + [identity]]
        ]
        assert ranks == expected
        print("Variation ranks", *ranks)

    for a, h in product(map(Fraction, range(5)), repeat=2):
        assert cubic(a, h) == linear(
            *[(a ** (3 - i) * h**i, x) for i, x in enumerate(u)]
        )
        d = a**3 + h**3
        op = operator(1 - a, h)
        for length in [1, 2]:
            anomaly({w: m for w, m in op.items() if len(w) == length})
        for n in [4, 5, 7]:
            r = colour(op, n)
            z = linear(*[(x, split(w, n, 1 - a, h)) for w, x in r.items()])
            assert z == colour(linear((h * d, identity)), n)
    print("Separate trace profiles cancel. Colour transport checked in 4,5,7 colours")


if __name__ == "__main__":
    main()
