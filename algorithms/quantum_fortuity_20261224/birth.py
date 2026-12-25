"""Exact level-18 examples that become primitive and fortuitous on the second page transition."""

from fractions import Fraction
from functools import cache
import gzip
import json
from cayley import collect
from couplings import HERE, P, add
from fermat import (
    action,
    basis,
    character,
    combination,
    first_correction,
    second_correction,
    identities,
    loop,
    scaled,
    tree,
)
from flavours import extra, PHASES
from leigh import deg, multiply, normal, matrix
from singlets import factors, five, mixed, single, rotate


def read(rows, entries):
    v = {}
    for j, a, b in entries:
        assert 0 <= j < len(rows) and a and b > 0 and rows[j] not in v
        v[rows[j]] = Fraction(a, b)
    return v


def pairing(test, u):
    return sum((x * test[w] for w, x in u.items() if w in test), Fraction(0))


def substitute(col, order):
    # Apply a flavour substitution to the written word including the duals.
    z = {}
    for v, x in col.items():
        ts = tuple(
            tuple(
                ((order[i % 3] + 3 * (i // 3) if i < 6 else i), p, m) for i, p, m in t
            )
            for t in v
        )
        k, s = normal(ts)
        if s:
            add(z, s * x, {k: 1})
    return z


def cyclic(u):
    return [substitute(u, o) for o in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]]


def cayley(x, b, polar=None):
    # C(x;b) or its linear variation in direction polar. Every term
    # has a single test matrix b. Write the jet names as strings.
    out = {}
    for r, form in [
        (1, "BXXXX"),
        (Fraction(-1, 2), "XX BXX"),
        (Fraction(-1, 3), "XXX BX"),
    ]:
        where = [i for i, c in enumerate(form) if c == "X"] if polar else [None]
        for k in where:
            w = "".join(
                (polar if j == k else {"B": b, "X": x, " ": " "}[c])
                for j, c in enumerate(form)
            )
            add(out, r, combination([(1, w)], check=False))
    return out


def polarized():
    d = combination([(1, "X-L+"), (-1, "X+L-")], check=False)
    c = add(cayley("Y", "Z"), 1, cayley("Z", "Y"))
    add(c, -1, cayley("X", "Z", "Y"))
    r = add(cayley("X", "L+", "X-"), -1, cayley("X", "L-", "X+"))
    return scaled(
        Fraction(3, 4), add(multiply(d, c), -1, multiply(collect([(1, "YZ")]), r))
    )


@cache
def undotted(d, y):
    # Representatives spanning the surviving leading terms at (7,5).
    # The other rows deliberately use the larger space of all classical cycles.
    if (d, y) == (7, 5):
        u = (
            five()[0]
            + [mixed]
            + [collect([(1, w)]) for w in ["XX XAA", "XY YBB", "XZ ZCC"]]
        )
        v = extra(PHASES[0]) + [collect([(1, w)]) for w in ["ZZ YBB", "YY ZCC"]]
        t = extra(PHASES[1]) + [collect([(1, "YZ XAA")])]
        assert list(map(len, [u, v, t])) == [9, 4, 2]
        return [z for f in u + v + t for z in cyclic(f)]
    return [u for k in range(3) for u in factors((d, k, 0, 0), y, 4)]


def proper(test):
    total = 0
    for y in (2, 3):
        for d in range(y, y + 3):
            for a in undotted(d, y):
                for b in undotted(9 - d, 7 - y):
                    v = multiply(a, b)
                    assert not pairing(test, v)
                    total += 1
    return total


def spin_zero(v):
    # J_- J_+ has eigenvalues 0, 2 and 6 in these weight-zero rows.
    for d in (2, 6):
        v = add(dict(v), Fraction(-1, d), rotate(rotate(v, True), False))
    assert not rotate(v, True) and not rotate(v, False)
    return v


def check(word, data):
    j = collect([(1, word)])
    u = multiply(single, j)
    p = multiply(P, j)
    ph = character(next(iter(u)))
    c = (ph[1] + 2 * ph[2]) % 3
    weights = ((9, c, 0, 0), (6, c, 1, 1), (3, c, 2, 2))
    src = [basis(a, 7 - i, ph) for i, a in enumerate(weights)]
    out = [basis(a, 8 - i, ph) for i, a in enumerate(weights)]
    assert ph in [(1, 2, 0), (1, 1, 1)] and ph != (0, 0, 0)
    assert all(not basis((0, c, 3, 3), d, ph) for d in (4, 5))
    a = read(src[1], data["first"])
    b = read(src[2], data["second"])
    leading = read(src[0], data["leading"])
    tests = [
        read(row, data[k])
        for row, k in zip(out, ["top", "middle", "bottom"], strict=True)
    ]

    # Tree variation is a known polarized four-colour identity. Last equality
    # holds already on universal trace words at projection denominator four.
    ch = polarized()
    if word == "YY":
        ch = substitute(ch, (0, 1, 1))
    assert ch and action(a, 4, tree) == ch
    assert add(action(a, 4, loop), 1, action(b, 4, tree)) == p
    assert not action(b, 4, loop)
    assert not action(u, 4, tree)
    for n in [3, 4, 5]:
        for v in [single, first_correction(n)]:
            assert action(multiply(v, j), n, loop) == multiply(action(v, n, loop), j)
    assert not add(
        action(u, 4, loop), 1, action(multiply(first_correction(4), j), 4, tree)
    )
    assert spin_zero(a) == a and spin_zero(ch) == ch
    x1 = spin_zero(add(multiply(first_correction(4), j), Fraction(-16, 3), a))
    x2 = spin_zero(add(multiply(second_correction(4), j), Fraction(-16, 3), b))
    assert add(action(u, 4, loop), 1, action(x1, 4, tree)) == scaled(
        Fraction(-16, 3), ch
    )
    assert not add(action(x1, 4, loop), 1, action(x2, 4, tree))
    assert not action(x2, 4, loop)
    print(
        word,
        "finite preimage",
        len(a),
        len(b),
        "Cayley terms",
        len(ch),
        "completed singlet rows",
        len(u),
        len(x1),
        len(x2),
    )

    # A single identity on the unprojected universal matrix rules out
    # all ancestors, with no selection of a tree basis for the comparison.
    for i, row in enumerate(src):
        t = tests[i]
        nxt = tests[i + 1] if i < 2 else {}
        for v in row:
            assert (
                sum(sorted((deg[k] for tr in v for k, p0, m in tr), reverse=True)[:3])
                <= 5
            )
            val = pairing(t, tree(v, 4)) + pairing(nxt, loop(v, 4))
            assert val == leading.get(v, 0)
            if i == 2:
                assert not loop(v, 4)
    # Allow every four-colour relation in the last equation while imposing
    # the first two equations before finite identities. No solution remains.
    final_rel = identities(weights[2], 6, 4, ph)
    final_rank = matrix(out[2], final_rel).rank()
    assert (len(final_rel), final_rank) == {"YY": (69, 49), "YZ": (102, 76)}[word]
    assert all(not pairing(tests[2], r) for r in final_rel)
    assert pairing(tests[1], ch) == Fraction(-3, 16)
    assert pairing(tests[2], p) == Fraction(3, 16)
    assert not action(ch, 4, tree) and not action(ch, 4, loop)
    assert not action(p, 4, tree) and not action(p, 4, loop)
    print(
        word,
        "final identities, rank",
        len(final_rel),
        final_rank,
        "dual on middle identity, final partner",
        pairing(tests[1], ch),
        pairing(tests[2], p),
    )
    assert pairing(leading, u) == 1
    assert [pairing(leading, r) for r in cyclic(u)] == [1, 0, 0]
    before = basis(weights[0], 6, ph)
    rel = identities(weights[0], 7, 4, ph)
    assert all(not pairing(leading, tree(v, 4)) for v in before)
    assert all(not pairing(leading, r) for r in rel)
    count = proper(leading)
    print(
        word,
        "universal columns",
        list(map(len, src)),
        "finite identities",
        len(rel),
        "incoming",
        len(before),
        "products tested",
        count,
        "values 1 0 0, 3/16",
    )
    return a


def overlap():
    # Y occurs only once and is an arbitrary traceless test matrix.
    k = collect(
        [
            (1, "XY XAAA"),
            (4, "XAXAYA"),
            (4, "XAY XAA"),
            (-2, "XAYXAA"),
            (-2, "XYAXAA"),
            (2, "XYAAXA"),
            (-2, "XXYAAA"),
            (2, "XAXAAY"),
            (-2, "XXAAYA"),
            (2, "XXAA YA"),
        ]
    )
    r = add(dict(single), Fraction(1, 4), collect([(1, "XX XAA")]))
    residue = add(action(k, 4, tree), -3, multiply(r, collect([(1, "XY")])))
    assert residue
    wt = (9, 1, 0, 0)
    ph = (2, 1, 0)
    letters = [0, 0, 0, 0, 1, 3, 3]

    def keep(t):
        return sorted(i for tr in t for i, p, m in tr) == letters

    v = [t for t in basis(wt, 7, ph) if keep(t)]
    rel = [u for u in identities(wt, 7, 4, ph) if keep(next(iter(u)))]
    r0 = matrix(v, rel).rank()
    assert matrix(v, rel + [residue]).rank() == r0 == 11
    print(
        "Shared-flavour identity",
        len(v),
        len(rel),
        r0,
        "directions among all 18 bilinears",
        9,
    )


def main():
    overlap()
    data = json.loads(gzip.decompress((HERE / "birth.json.gz").read_bytes()))
    yz = check("YZ", data["YZ"])
    yy = check("YY", data["YY"])
    assert substitute(yz, (0, 1, 1)) == yy
    # Six directed pairs with repeated spectator, one orbit of three
    # with both other flavours. Distinct characters suffice for the former.
    exponents = {(a, b, 3 - a - b) for a in range(3) for b in range(3) if a != b}
    assert len(exponents) == 6 and (1, 1, 1) not in exponents
    print(
        "Independent primitive directions first lost by the comparison at order two",
        6 + 3,
    )


if __name__ == "__main__":
    main()
