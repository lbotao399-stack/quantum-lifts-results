"""Level twelve at four colours. Explicit representatives in rational trace columns."""

from collections import Counter
from fractions import Fraction
from itertools import permutations
from birth import cyclic, substitute
from couplings import add
from fermat import action, combination, tree, loop, scaled
from singlets import rotate
from leigh import space
from traces18 import flip, reverse, integral, rank


def column(*terms):
    return combination(terms, check=False)


def odd(v):
    w = Counter(v)
    for k, c in v.items():
        a, s = reverse(k)
        w[a] -= c * s
    return {k: c for k, c in w.items() if c}


def curl(v):
    w = Counter(v)
    for k, c in v.items():
        a, s = flip(k)
        w[a] -= c * s
    return {k: c for k, c in w.items() if c}


def neutral_seed(v):
    # Antisymmetrize Y,Z and subtract the cyclic image.
    a = add(v.copy(), -1, substitute(v, (0, 2, 1)))
    return add(a.copy(), -1, cyclic(a)[1])


def seeds():
    u = odd(
        column((1, "XYCYZ"), (1, "XYYZC"), (1, "XYZYC"), (-1, "XYZ YC"), (-1, "XYC YZ"))
    )
    du = odd(curl(column((2, "XYY-L+"), (-6, "XYL-Y+"), (-2, "XY- YL+"))))
    v = neutral_seed(odd(column((4, "XYZ XA"), (3, "XX YZA"), (-12, "XXYZA"))))
    dv = neutral_seed(
        odd(curl(column((-28, "XYZ-L+"), (-24, "XY- ZL+"), (4, "XY-ZL+"))))
    )
    return (u, du), (v, dv)


def cayley(a, b, x, polarization=None):
    """Trace [a,b] times the traceless four-colour characteristic equation."""
    raw = [
        (1, x * 4),
        (-Fraction(1, 2), x * 2 + " " + x * 2),
        (-Fraction(1, 3), x + " " + x * 3),
    ]
    words = []
    for c, f in raw:
        names = (
            [f]
            if polarization is None
            else [f[:j] + polarization + f[j + 1 :] for j in range(len(f)) if f[j] == x]
        )
        for z in names:
            words.extend([(c, a + b + z), (-c, b + a + z)])
    return column(*words)


def primitives():
    a = odd(column((1, "XXAB"), (-1, "XBYB"), (Fraction(1, 4), "XF YY")))
    b = neutral_seed(odd(column((Fraction(4, 3), "XY ZF"), (4, "XYCC"), (6, "YAZA"))))
    return a, b


def representatives():
    (u, du), (v, dv) = seeds()
    cols = [(substitute(u, g), substitute(du, g)) for g in permutations(range(3))]
    cols += list(zip(cyclic(v)[:2], cyclic(dv)[:2], strict=True))
    return cols


def run():
    (u, du), (v, dv) = seeds()
    assert action(u, 4, tree) == cayley("X", "Y", "Z", "Y")
    w = cayley("Y", "Z", "X")
    assert action(v, 4, tree) == scaled(-24, add(w.copy(), -1, cyclic(w)[1]))
    identities = []
    hits = []
    for a, b in representatives():
        assert odd(a) == scaled(2, a) and odd(b) == scaled(2, b)
        assert not rotate(b, True) and not rotate(b, False)
        identities.append(integral(action(a, 4, tree)))
        x = action(a, 4, loop)
        hits.append(integral(x))
        assert x == scaled(-1, action(b, 4, tree)) and x
        assert not action(b, 4, loop)
    assert rank(identities) == 8
    for (a, b), k in zip(seeds(), primitives(), strict=True):
        pure = add(a.copy(), 1, action(k, 4, tree))
        assert action(pure, 4, tree) == action(a, 4, tree)
        assert not action(pure, 4, loop)
        # The two completions differ by a boundary and a closed dotted state.
        diff = add(b.copy(), 1, action(k, 4, loop))
        assert not action(diff, 4, tree)
    matter = []
    gauge = []
    for charge in range(3):
        for t in space((6, charge, 0, 0), 4):
            cols = gauge if any(i == 6 for trace in t for i, _, _ in trace) else matter
            cols.append(integral(action(action(odd({t: 1}), 4, tree), 4, loop)))
    rr = [
        rank(rows)
        for rows in [matter, matter + hits, matter + gauge, matter + gauge + hits]
    ]
    print(
        "Triangle ranks on matter boundaries, adjoining seeds, all boundaries, adjoining seeds",
        rr,
    )
    assert rr[1] - rr[0] == 8 and rr[2] == rr[3]
    print(
        "Leading and correction lengths",
        [(len(a), len(b)) for a, b in ((u, du), (v, dv))],
    )
    print(
        "Eight identities of rank",
        rank(identities),
        "triangle rank on the displayed representatives",
        rank(hits),
    )
    print("All first corrections close before identities on both dotted rows.")


if __name__ == "__main__":
    run()
