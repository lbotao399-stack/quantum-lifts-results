"""Two missing scalar identities, the trace variation and its one-loop anomaly."""

from flint import fmpq_poly
from birth import cyclic
from couplings import add
from covariant import leading
from fermat import action, scaled, tree, loop
from leigh import derivative, multiply, trace_relations
from operators import cayley, column, curl, odd
from pencil import (
    apply,
    charge,
    diagonal,
    inputs,
    matrix,
    permanent,
    project,
    split_at,
    triangle_at,
    value,
)
from traces18 import rank, integral


def orbit(v):
    x, y, z = cyclic(v)
    return add(add(x, 1, y), 1, z)


def dotted(*terms):
    return orbit(odd(curl(column(*terms))))


def operators():
    e = orbit(leading("X", "Y", "Z"))
    e1 = dotted((-12, "XYZ-L+"), (-8, "XY- ZL+"))
    t = dotted((1, "XYZL-L+"))
    s = column((1, "L-L+"))
    hs = multiply(odd(column((1, "XYZ"))), s)
    k = orbit(column((1, "XA")))
    p = orbit(odd(column((1, "XXYZA"), (-1, "XYZXA"))))
    p1 = dotted((-1, "XY- ZL+"))
    return e, e1, t, s, hs, k, p, p1


def identities():
    e, e1, t, s, hs, k, p, p1 = operators()
    # The term 18 Phi(W) for the two basis cubics. Polarize the mixed
    # identity by using T=aX+bY+cZ and taking coefficient a b c^2.
    from itertools import permutations
    from leigh import normal

    phi = orbit(cayley("X", "Y", "Z"))
    mixed = {}
    for key, x in cayley("X", "Y", "Z").items():
        for order in sorted(set(permutations((0, 1, 2, 2)))):
            it = iter(order)
            w, sgn = normal(
                tuple(
                    tuple((next(it) if j == 2 else j, d, f) for j, d, f in tr)
                    for tr in key
                )
            )
            if sgn:
                add(mixed, x * sgn, {w: 1})
    assert apply(e, split_at, None) == scaled(6, phi)
    assert apply(e, split_at, 0) == scaled(6, mixed)
    assert rank([integral(phi), integral(mixed)]) == 2
    for h in (None, 0, 1):
        assert apply(k, triangle_at, h) == scaled(48, s)
        assert not apply(e1, triangle_at, h)
        hit = add(apply(e, triangle_at, h), 1, apply(e1, split_at, h))
        assert hit == add(scaled(32, t), -48, hs)
        for v in (t, s, hs):
            assert not apply(v, split_at, h) and not apply(v, triangle_at, h)
    assert not action(p, 4, tree)
    # Every single-trace pair of occupied slots on p can leave at most
    # one empty colour line. The adjoint commutators kill singlet exchange.
    for n in (4, 5, 6, 9):
        assert not action(p, n, tree) and not action(p1, n, loop)
        hit = add(action(p, n, loop), 1, action(p1, n, tree))
        assert hit == add(scaled(-n, t), -6, hs)
    print(
        "Trace current -> 48 S, trace variation -> 32 T - 48 H S, extra pure source -> -4 T - 6 H S."
    )


def check(label, cols, expected, drop=False):
    diag = diagonal([q for q, v in cols])
    factors = [z for z in diag if z.degree()]
    assert len(diag) == expected and factors == (
        [fmpq_poly([-1, 0, 0, 1])] if drop else []
    ), (label, diag)
    plain = [rank([integral(value(q, h)) for q, v in cols]) for h in (-2, 0, 1, 2)]
    plain.append(rank([integral(v) for q, v in cols]))
    assert plain == [expected, expected, expected - drop, expected, expected - drop], (
        label,
        plain,
    )
    print(
        label,
        expected,
        "nonconstant factors",
        list(map(str, factors)),
        "ranks at -2, 0, 1, 2 and pure",
        plain,
    )


def complete():
    for w, sizes, ranks in [
        ((6, 0, 0), (0, 3, 11, 19, 10), (0, 3, 8, 9)),
        ((3, 1, 1), (0, 5, 11, 4), (0, 5, 2)),
        ((3, 1, 0), (0, 2, 4), (0, 1)),
    ]:
        ns = tuple(len(inputs(w, y, 0)) for y in range(2, sum(w) + 1))
        assert ns == sizes
        print("Invariant row", w, "dimensions from length two", ns)
        for y, r in enumerate(ranks, 2):
            if r:
                check(
                    f"Invariant tree {w} from {y}",
                    matrix(w, y, 0),
                    r,
                    w == (6, 0, 0) and y == 5,
                )

    singlet = (6, 0, 0)
    dotted = (3, 1, 1)
    rel = [
        permanent(v, 0, 0)
        for c in range(3)
        for v in trace_relations((6, c, 0, 0), 6, 4)
        if not charge(next(iter(v)))
    ]
    assert rank([integral(v) for q, v in rel]) == 2
    base = matrix(singlet, 5, 0)
    check("Tree with the two relations", base + rel, 10, True)
    middle = matrix(dotted, 4, 0)
    block = middle.copy()
    for k, (q, v) in zip(inputs(singlet, 5, 0), base, strict=True):
        term = project(triangle_at(k, 0), 1, 0)
        assert all(term == project(triangle_at(k, h), 1, 0) for h in (None, 1))
        block.append(([add(q[0].copy(), 1, term), q[1]], add(v.copy(), 1, term)))
    check("Full universal map", block, 11)
    check("Full map with the two relations", block + rel, 13)
    e, e1, t, s, hs, k, p, p1 = operators()
    test = add(scaled(32, t), -48, hs)
    check(
        "Dotted output including T and H S",
        middle + [permanent(v, 1, 0) for v in (t, hs)],
        4,
    )
    check(
        "Universal images with the trace anomaly", block + [permanent(test, 1, 0)], 12
    )
    check("Finite images with H S", block + rel + [permanent(hs, 1, 0)], 14, True)

    # The two undotted products are independent at every h and at pure cubes.
    j = [column((1, v)) for v in ("XX", "YZ")]
    q = [odd(column((1, "YZA"))), odd(column((-1, "XYB")))]
    products = []
    for a in j:
        u = [project(multiply(x, a), 0, 0) for x in q]
        products.append((u, u[1]))
    base = matrix(singlet, 4, 0)
    check("Incoming plus undotted products", base + products, 10)
    assert rank([integral(v) for x, v in base + products + [permanent(p, 0, 0)]]) == 11
    check("Including the trace variation", base + products + [permanent(e, 0, 0)], 11)
    assert (
        rank(
            [
                integral(v)
                for x, v in base + products + [permanent(z, 0, 0) for z in (p, e)]
            ]
        )
        == 12
    )
    a = matrix(dotted, 3, 0)
    g = column((1, "XL+"))
    dr = [permanent(derivative({v: 1}, 2), 1, 0) for v in inputs((3, 1, 0), 4, 0)]
    prod = [permanent(multiply(derivative(z, 2), g), 1, 0) for z in j]
    check("Incoming plus translations", a + dr, 8)
    check("Adding relative derivatives", a + dr + prod, 9)


def run():
    identities()
    complete()


if __name__ == "__main__":
    run()
