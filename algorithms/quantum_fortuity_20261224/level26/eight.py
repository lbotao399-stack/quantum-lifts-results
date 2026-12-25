"""Exact level-26 tests for mixed and repeated spectator flavours in SU(8)."""

import sys

from flint import fmpq

from blocks26 import Tail, first_cycles, new_corrections, second, tree, triangle
from cayley import collect
from couplings import P, add
from exact26 import independent, kernel, rank, reduce_column
from leigh import multiply, normal, split
from lower26 import product_candidates
from relations26 import leading
from spaces26 import DIAGONAL, MIXED
from third22 import products, total
from traces18 import integral, primitive
from triangle import one
from words22 import clear, project_column

SECTORS = {"mixed": (MIXED, 1), "even": (DIAGONAL, 1), "odd": (DIAGONAL, -1)}
# First tree dimensions, ranks after rows 3,2 and all first cycles,
# identity counts at row 1 and independent first corrections.
EXPECTED = {
    "mixed": ((306, 118, 429), (8331, 95418, 95613), (325, 734, 302, 432), (47, 0, 27)),
    "even": ((464, 181, 519), (4368, 83940, 84195), (314, 660, 283, 377), (46, 2, 21)),
    "odd": ((408, 212, 407), (4362, 83814, 83988), (293, 648, 263, 385), (38, 0, 17)),
}
# At depth 2 and 3: universal rank, rank of finite correction space,
# rank after adding universal sources, rank also allowing extra first matches.
RANKS = {
    "mixed": ((27, 65, 91, 91), (28, 67, 94, 94)),
    "even": ((53, 60, 112, 114), (54, 63, 117, 119)),
    "odd": ((21, 51, 71, 71), (22, 54, 76, 76)),
}


def relabel(u):
    """Cycle X,Y,Z, taking the distinguished X to Y in phase (0,2,2)."""
    z = {}
    for w, c in u.items():
        k, s = normal(
            tuple(
                tuple(((1, 2, 0, 4, 5, 3, 6, 7)[i], g, h) for i, g, h in t) for t in w
            )
        )
        add(z, c * s, {k: 1})
    return z


def targets(tail):
    mixed = tail.phase == MIXED

    def times(u, word, p):
        return tail.column(
            multiply(u if mixed else relabel(u), collect([(1, word)])), p
        )

    names = ["XX XYXZ", "XX XY XZ"] if mixed else ["YY YZYZ", "YY YZ YZ"]
    partners = [times(P, k, 2) for k in names]
    third = times(total(list(products()), [12, -11, 8]), "YZ" if mixed else "ZZ", 3)
    return partners, third


def solve(u, tail, cols, names, piv):
    """No rescaling of the source or its corrections. Use actual defining traces."""
    t, g = {}, {}
    for w, c in u.items():
        add(t, c, project_column(split(w, 8, None, 1), 0, tail.sign))
        add(g, c, triangle(w, 1, tail.sign, names))
    assert not t
    r, pre = reduce_column(piv, g, witness=True)
    assert not r
    z = {}
    for j, c in pre.items():
        a = tail.column(one(cols[j], 8, None, 1), 2)
        for i, x in a.items():
            z[i] = z.get(i, 0) - c * fmpq(x.numerator, x.denominator)
    return tail.reduce(z)


def directions(tail, cols, names, piv, alternatives):
    if tail.phase == MIXED:
        a, b, d = "XX XXAXA XYXZ", "XX XXAXA XY XZ", "XX XX XXAXA YZ"
    else:
        a, b, d = "YY YYBYB YZYZ", "YY YYBYB YZ YZ", "YY YY YYBYB ZZ"
    source = [[(1, a)], [(1, b)], [(1, a), (-1, b)], [(1, d)]]
    vals = [solve(collect(x), tail, cols, names, piv) for x in source]
    u, v, psi, phi = vals
    assert not total([u, v, psi], [1, -1, -1])
    partners, third = targets(tail)
    for example, target in zip([u, v], partners, strict=True):
        assert not add(second(example), -fmpq(32, 3), second(tail.reduce(target)))
    assert not second(phi) and not add(dict(phi), 768, tail.reduce(third))
    assert rank([second(u), second(v)]) == 2 and phi
    # Both extra product combinations with a tree-closed representative have
    # zero obstruction even before the finite correction identities are used.
    for w in alternatives:
        assert not solve(w, tail, cols, names, piv)
    print(
        "Universal d2 coefficient 32/3, d3 coefficient -768, product alternatives with zero obstruction",
        len(alternatives),
        flush=True,
    )
    return vals


def project(v, depth):
    return second(v) if depth == 2 else v


def restricted(base, extra, depth):
    """All dependencies of the extra columns modulo the base, in input coordinates."""
    m = len(base)
    deps = kernel([project(v, depth) for v in base + extra])
    return [
        primitive({j - m: c for j, c in y.items() if j >= m})
        for y in deps
        if max(y) >= m
    ]


def check_pair(key, fin, late, vals):
    u, v, psi, phi = vals
    assert not restricted(fin, [u], 2)
    assert len(restricted(fin, [u, v], 2)) == 1
    assert restricted(fin, [psi, phi], 2) == [{0: 1}, {1: 1}]
    last = restricted(fin, [psi, phi], 3)
    if key == "mixed":
        assert len(last) == 1 and set(last[0]) == {0, 1}
        assert 3 * last[0][0] + 88 * last[0][1] == 0
        assert not restricted(fin, [phi], 3)
    else:
        assert not last
    # Can one keep the first equation universal and impose identities only
    # on the second? This is sufficient at depth two except in odd exchange.
    assert bool(restricted(late, [psi], 2)) == (key != "odd")
    assert not restricted(late, [psi, phi], 3)
    print(
        "Finite kernel dimensions on the two sources at orders 2,3",
        2,
        len(last),
        "unweighted relation",
        last,
        flush=True,
    )


def census(key, fin, universal, matches):
    for depth in (2, 3):
        a, b, c = [
            [project(v, depth) for v in block] for block in (fin, universal, matches)
        ]
        basis = [b[j] for j in independent(b)]
        allr = rank(a + basis)
        test = (len(basis), rank(a), allr, rank(a + basis + c) if c else allr)
        print(
            "Depth",
            depth,
            "universal,finite corrections,with universal sources,with first matches",
            *test,
            flush=True,
        )
        assert test == RANKS[key][depth - 2]


def run(key):
    phase, sign = SECTORS[key]
    print("Sector", key, phase, "exchange", sign, flush=True)
    alternatives = leading(phase, sign, product_candidates() if phase == MIXED else [])
    first_tree, _, _, cycles0 = tree(phase, sign, 0)
    inputs = [{first_tree[i]: c for i, c in v.items()} for v in cycles0]
    del first_tree, cycles0, _
    cols, names, piv, cycles = tree(phase, sign, 1)
    first, solves = first_cycles(inputs, sign, names, piv)
    assert (len(inputs), len(first), len(cycles)) == EXPECTED[key][0]
    extra, postponed, info = new_corrections(phase, sign, names, piv, first)
    assert info == EXPECTED[key][2]
    tail = Tail(phase, sign)
    tail.build()
    late = tail.last_identities()
    assert (len(extra), len(postponed), len(late)) == EXPECTED[key][3]
    partners, _ = targets(tail)
    before = [integral(second(tail.reduce(v))) for v in late + partners]
    assert rank(before) == rank(before[:-2]) + 2
    print("Rank on two partners in finite tree quotient", 2, flush=True)
    tail.add_cycles(cols, cycles)
    assert tuple(tail.ranks) == EXPECTED[key][1]
    vals = directions(tail, cols, names, piv, alternatives)
    del names, piv, cycles
    clear()

    def reduced(vs):
        return [primitive(integral(tail.reduce(x))) for x in vs]

    late = reduced(late)
    fin = late + reduced(tail.apply(cols, extra))
    check_pair(key, fin, late, vals)
    data = reduced(tail.apply(cols, solves + postponed))
    census(key, fin, data[: len(solves)], data[len(solves) :])
    print("Verified", key, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(sys.argv[1])
