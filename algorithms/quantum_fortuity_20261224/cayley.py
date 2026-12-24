"""Four colours. Verify the polynomial identity before imposing any trace relation."""

from collections import Counter
from fractions import Fraction
from itertools import product
from leigh import (
    q,
    h,
    normal,
    ferm,
    split,
    derivative,
    trace_relations,
    space,
    additional,
    ops,
    multiply,
    matrix,
    borders,
    counts,
)


def letter(a):
    if a == "L":
        return (7, 1, 0)
    return ("XYZABCF".index(a.upper()), int(a.islower()), 0)


def traces(s):
    return tuple(tuple(map(letter, w)) for w in s.split())


def collect(data):
    v = Counter()
    for factor, w in data:
        key, sign = normal(traces(w))
        if sign:
            v[key] += sign * factor
    return {k: x for k, x in v.items() if x}


def operator(q, h):
    # Each name in one row carries the coefficient shown on the left.
    d = (1 - q) ** 3 + h**3
    table = [
        (-24 * q * d, "XXZy", "XXzY", "XxZY"),
        (6 * d, "XY Xz", "XZ CL"),
        (-6 * d, "XY BL"),
        (18 * h * d, "XYYy"),
        (12 * h * d, "XYyY"),
        (6 * q * d, "Xy XZ"),
        (-3 * h * d, "Xy YY"),
        (6 * h * d, "XyYY"),
        (-18 * h * d, "XZZz"),
        (-12 * h * d, "XZzZ"),
        (-24 * d, "XZCL"),
        (3 * h * d, "Xz ZZ"),
        (-6 * h * d, "XzZZ"),
        (-6 * h**3, "XB YL"),
        (24 * d, "XBYL"),
        (6 * h**3, "XC ZL"),
        (2 * d, "XL YB"),
        (-2 * d, "XL ZC"),
        (-6 * h**2 * (1 - q), "YA ZL", "YL ZA"),
        (-6 * h * (1 - q) ** 2, "YC YL"),
        (6 * h * (1 - q) ** 2, "ZB ZL"),
    ]
    return collect((r, w) for r, *names in table for w in names)


def polarization(y):
    # [u] Tr L ((Y+uX)^4 - Tr((Y+uX)^2)(Y+uX)^2/2
    #                         - Tr((Y+uX)^3)(Y+uX)/3).
    terms = []
    for a, w in [
        (1, "LYYYY"),
        (Fraction(-1, 2), "YY LYY"),
        (Fraction(-1, 3), "YYY LY"),
    ]:
        for i, v in enumerate(w):
            if v == "Y":
                terms.append(
                    (a, w[:i].replace("Y", y) + "X" + w[i + 1 :].replace("Y", y))
                )
    return collect(terms)


def apply(v, q, h):
    out = Counter()
    for w, r in v.items():
        for key, s in split(w, 4, q, h).items():
            out[key] += r * s
    return {k: x for k, x in out.items() if x}


def difference(f, g):
    v = Counter(f)
    v.subtract(g)
    return {k: x for k, x in v.items() if x}


def anomaly(v):
    # Two auxiliary even matrix slots, symmetrized. Their labels have zero
    # species and distinct high derivative numbers, outside the input support.
    z = Counter()
    count = 0
    for w, x in v.items():
        pos = [(i, j, a) for i, t in enumerate(w) for j, a in enumerate(t)]
        s = 1
        for i, j, (k, p, m) in pos:
            if 3 <= k <= 5:
                assert p == m == 0
                for other, r, a in pos:
                    if a != (k - 3, 0, 0):
                        continue
                    count += 1
                    for u, b in [(8, 9), (9, 8)]:
                        t = [list(word) for word in w]
                        t[i][j], t[other][r] = (0, u, 0), (0, b, 0)
                        key, e = normal(tuple(tuple(word) for word in t))
                        if e:
                            z[key] += s * e * x
            if ferm[k]:
                s = -s
    assert not any(z.values()), z
    return count


def reverse(w):
    def swap(v):
        return tuple((a, m, p) for a, p, m in v)

    out = Counter()
    for t, x in w.items():
        k, s = normal(tuple(swap(v) for v in t))
        if s:
            out[k] += s * x
    return out


def curl(w):
    return difference(derivative(w, 2), derivative(reverse(w), 1))


def main():
    wt = (4, 0, 1, 0)
    cy = polarization("Y")
    cz = polarization("Z")
    rel = trace_relations(wt, 5, 4)
    for i, v in [(2, cy), (3, cz)]:
        assert rel[i] == {k: -6 * x for k, x in v.items()}
    rhs = difference(cy, cz)
    assert rhs and curl(rhs)
    # Degree at most four in each variable, no evaluation denominators in q or h.
    for t, r in list(product(map(Fraction, range(5)), repeat=2)) + [(q, h)]:
        d = (1 - t) ** 3 + r**3
        u = operator(t, r)
        assert set(u) <= set(space(wt, 4))
        assert apply(u, t, r) == {k: 6 * r * d * x for k, x in rhs.items() if r * d * x}
        assert apply(curl(u), t, r) == {
            k: 6 * r * d * x for k, x in curl(rhs).items() if r * d * x
        }
        count = anomaly(u)
    print("Polynomial identity 25 points plus P14. Matched pairs at P14", count)
    assert count == 8 and h * ((1 - q) ** 3 + h**3) != 0
    u = operator(q, h)
    dy = [derivative({v: 1}, 1) for v in space((4, 0, 0, 0), 4)]
    assert additional(wt, 4, [z for _, _, z in ops(wt)] + dy + [u]) == 14
    sing = (4, 0, 1, 1)
    assert additional(sing, 4, [z for _, _, z in ops(sing)] + [curl(u)]) == 27
    print("Nonzero modulo products and translations at 11, new descendant at 14")


def singular_cubic():
    # At h=0 reduce the operator to a current product, scalar products
    # and a specified incoming vector. Polynomial degree at most four.
    for t in map(Fraction, range(5)):
        a = 1 - t
        current = collect([(1, "YB"), (-1, "ZC")])
        assert not apply(current, t, 0)
        j = multiply(collect([(1, "XL")]), current)
        scalar = collect(
            [
                (1, "XX Yz"),
                (1, "XX yZ"),
                (1, "Xx YZ"),
                (-1, "Xy XZ"),
                (-1, "xY XZ"),
                (-t, "XY Xz"),
                (-t, "XY xZ"),
            ]
        )
        k = collect(
            [
                (24, "XXa"),
                (24, "XxA"),
                (-24, "XyB"),
                (-24, "XCz"),
                (-24, "XFL"),
                (-24, "xYB"),
                (-24, "BCL"),
                (-24 * t, "XBy"),
                (-24 * t, "XbY"),
            ]
        )
        ans = Counter()
        for d, col in [(2 * a**3, j), (6 * a**3, scalar), (a**2, apply(k, t, 0))]:
            for v, m in col.items():
                ans[v] += d * m
        assert not difference(operator(t, 0), ans)
    # Set s=(1-q)/h. The currents close modulo 1+s^3.
    for s, r in product(map(Fraction, range(5)), repeat=2):
        t = 1 - r * s
        jy = collect([(1, "XB"), (-s, "ZA"), (s * s, "YC")])
        jz = collect([(-1, "XC"), (s, "YA"), (-s * s, "ZB")])
        assert apply(jy, t, r) == collect([(r * (1 + s**3), "XYY")])
        assert apply(jz, t, r) == collect([(-r * (1 + s**3), "XZZ")])
        assert anomaly(jy) == anomaly(jz) == 0
        b = Counter()
        for v, f in [(jy, "YL"), (jz, "ZL")]:
            b.update(multiply(v, collect([(1, f)])))
        rest = difference(operator(t, r), {k: -6 * r**3 * x for k, x in b.items()})
        # The remainder is D times the first part of the table.
        d = (1 - t) ** 3 + r**3
        assert rest == collect(
            [
                (-24 * t * d, "XXZy"),
                (-24 * t * d, "XXzY"),
                (-24 * t * d, "XxZY"),
                (6 * d, "XY Xz"),
                (6 * d, "XZ CL"),
                (-6 * d, "XY BL"),
                (18 * r * d, "XYYy"),
                (12 * r * d, "XYyY"),
                (6 * t * d, "Xy XZ"),
                (-3 * r * d, "Xy YY"),
                (6 * r * d, "XyYY"),
                (-18 * r * d, "XZZz"),
                (-12 * r * d, "XZzZ"),
                (-24 * d, "XZCL"),
                (3 * r * d, "Xz ZZ"),
                (-6 * r * d, "XzZZ"),
                (24 * d, "XBYL"),
                (2 * d, "XL YB"),
                (-2 * d, "XL ZC"),
            ]
        )
    assert anomaly(current) == 2
    print("Cubic singularities. Current and boundary identities verified")


def last_row():
    # A possible remainder after the leading equality is always a translation.
    v = {((letter("X"), (7, 0, 1), (7, 1, 0)),): 1}
    assert not apply(v, q, h)
    for n in (3, 4, 5):
        wt = (1, 0, 2, 1)
        rows = space(wt, 3)
        inc = borders(wt, 3, n)
        assert counts(wt, 3, n)[-1] == 1 and counts((1, 0, 3, 0), 3, n)[-1] == 0
        assert (
            matrix(rows, inc + [derivative(v, 1)]).rank() - matrix(rows, inc).rank()
            == 1
        )
        assert counts((4, 0, 1, 0), 3, n)[-1] == 0
    print("The other spin-half row is generated by one derivative")


def deformation():
    # This differential varies h in the potential, with loop order fixed.
    wt = (4, 0, 1, 0)
    out = space(wt, 5)
    tests = [
        collect([(1, "XL YYY"), (-1, "XL ZZZ")]),
        collect([(2, "XL XXX"), (-1, "XL YYY"), (-1, "XL ZZZ")]),
    ]
    for t in [q, Fraction(1)]:
        for n in [3, 4, 5]:
            cols = [split(v, n, t, 0) for v in space(wt, 4)] + trace_relations(wt, 5, n)
            base = matrix(out, cols).rank()
            gains = [
                matrix(out, cols + z).rank() - base
                for z in [[tests[0]], [tests[1]], tests]
            ]
            assert gains == ([0, 1, 1] if n == 4 and t != 1 else [1, 1, 2])
            print("h variation", t, "N", n, "boundary rank", base, "gains", *gains)


if __name__ == "__main__":
    main()
    singular_cubic()
    last_row()
    deformation()
