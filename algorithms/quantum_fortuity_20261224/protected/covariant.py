"""A single level-twelve formula for traceless variations of any symmetric cubic."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
from birth import cyclic, substitute
from couplings import add
from fermat import action, tree, loop, scaled
from leigh import normal, split
from operators import column, curl, odd, cayley
from singlets import rotate
from traces18 import rank, integral, echelon, modulo
from triangle import one


def leading(x, y, z):
    terms = []
    for r, i in zip("ABC", "XYZ", strict=True):
        for t, s in ((x + y, 1), (y + x, -1)):
            terms.extend(
                [
                    (s, t + z + r + i),
                    (s, t + i + z + r),
                    (s, t + r + z + i),
                    (s, t + i + r + z),
                    (-s, z + i + " " + t + r),
                    (-s, z + r + " " + t + i),
                    (-Fraction(s, 3), i + r + " " + t + z),
                ]
            )
    return column(*terms)


def correction(x, y, z):
    def seed(a, b):
        return column(
            (11, a + b + z + "-L+"),
            (-1, a + b + "- " + z + "L+"),
            (Fraction(32, 3), a + b + "-" + z + "L+"),
        )

    return odd(curl(add(seed(x, y), -1, seed(y, x))))


def traceless(f):
    off = [f(x, y, y) for x, y, _ in permutations("XYZ")]
    d = cyclic(f("X", "Y", "Z"))
    return off + [add(d[i].copy(), -1, d[i + 1]) for i in range(2)]


def cubic_split(v):
    """All ten coefficients of the tree action for Tr(T^3)/3, T=aX+bY+cZ."""
    out = Counter()
    for w, c in v.items():
        for i, t in enumerate(w):
            for j, (r, p, m) in enumerate(t):
                if r < 3:
                    continue
                assert r < 6 and p == m == 0
                for a, b in product(range(3), repeat=2):
                    degree = tuple(sorted([r - 3, a, b]))
                    pair = ((a, 0, 0), (b, 0, 0))
                    for ts, factor in (
                        ((t[:j] + pair + t[j + 1 :],), 1),
                        ((t[:j] + t[j + 1 :], pair), -Fraction(1, 4)),
                    ):
                        k, s = normal(w[:i] + ts + w[i + 1 :])
                        if s:
                            out[degree, k] += c * s * factor
    return {key: c for key, c in out.items() if c}


def derivative(x, y, z):
    """Coefficient of the variation T -> T+t z in Tr([x,y] CH_4(T))."""
    terms = Counter()
    for factor, text in [
        (1, "TTTT"),
        (-Fraction(1, 2), "TT TT"),
        (-Fraction(1, 3), "T TTT"),
    ]:
        for j, c in enumerate(text):
            if c != "T":
                continue
            for slots in product(range(3), repeat=3):
                it = iter(slots)
                word = "".join(
                    z if i == j else "XYZ"[next(it)] if a == "T" else a
                    for i, a in enumerate(text)
                )
                for k, s in column((1, x + y + word), (-1, y + x + word)).items():
                    terms[tuple(sorted(slots)), k] += factor * s
    return {k: c for k, c in terms.items() if c}


def trace_basis():
    # For every monomial T^3 extract its polarized trace identity.
    # det(X,Y,T) is the coefficient of Z. Use the quartic directly,
    # independently of the derivative construction.
    data = {}
    for w, c in cayley("X", "Y", "Z").items():
        for slots in product(range(3), repeat=4):
            it = iter(slots)
            k, s = normal(
                tuple(
                    tuple((next(it) if j == 2 else j, p, m) for j, p, m in t) for t in w
                )
            )
            if s:
                add(data.setdefault(tuple(sorted(slots)), {}), c * s, {k: 1})
    assert all(2 in key or not v for key, v in data.items())
    cols = [
        integral(data[(*mon, 2)]) for mon in combinations_with_replacement(range(3), 3)
    ]
    assert rank(cols) == 10
    return cols


def run():
    cols = trace_basis()
    piv = echelon(cols)
    check = []
    for x, y in (("X", "Y"), ("Y", "Z"), ("Z", "X")):
        for z in "XYZ":
            q = cubic_split(leading(x, y, z))
            assert q == derivative(x, y, z)
            for mon in combinations_with_replacement(range(3), 3):
                check.append(
                    integral({k: c for (deg, k), c in q.items() if deg == mon})
                )
    assert not modulo(piv, check)
    print(
        "Polarized identities",
        rank(cols),
        "independently checked cubic coefficients",
        len(check),
    )
    a, b = traceless(leading), traceless(correction)
    terms = []
    for u, v in zip(a, b, strict=True):
        assert odd(u) == scaled(2, u) and odd(v) == scaled(2, v)
        assert not rotate(v, True) and not rotate(v, False)
        assert not action(v, 4, loop)
        hit = action(u, 4, loop)
        assert hit == scaled(-1, action(v, 4, tree))
        assert all(one(k, 4, -1, 0) == one(k, 4, None, 1) for k in u)
        assert all(split(k, 4, -1, 0) == split(k, 4, None, 1) for k in v)
        terms.append(integral(hit))
    assert rank(list(map(integral, a))) == rank(terms) == 8

    # The diagonal generator differences annihilate the mixed symmetric cubic.
    # The off-diagonal seed has cyclic average twice the pure-cube variation.
    def mixed(k, n):
        return split(k, n, -1, 0)

    pure = [action(v, 4, tree) for v in a]
    other = [action(v, 4, mixed) for v in a]
    assert rank(list(map(integral, pure))) == 8
    assert rank(list(map(integral, other))) == 6 and not any(other[6:])
    assert pure[0] == cayley("X", "Y", "Z", "Y")
    assert pure[6] == scaled(3, add(cayley("X", "Y", "Z"), -1, cayley("Y", "Z", "X")))
    assert other[0] == scaled(2, substitute(pure[0], (2, 0, 1)))
    print(
        "Traceless sources and triangle images",
        rank(list(map(integral, a))),
        rank(terms),
    )
    print(
        "Pure and mixed scalar variation ranks",
        rank(list(map(integral, pure))),
        rank(list(map(integral, other))),
    )
    print(
        "Mixed variation sends the first identity to twice cyclic image",
        cyclic(pure[0]).index(scaled(Fraction(1, 2), other[0])),
    )
    return cols


if __name__ == "__main__":
    run()
