"""Smith rank tests on the whole transpose-invariant Hesse pencil, q=-1."""

from collections import Counter
from functools import cache
from fractions import Fraction
from flint import fmpq, fmpq_poly
from birth import cyclic
from couplings import add
from covariant import leading
from fermat import character
from leigh import derivative, multiply, space, split, trace_relations
from operators import column, odd
from traces18 import reverse, integral, rank, flip
from triangle import one


def charge(k):
    a, b, _ = character(k)
    return (a - b) % 3


@cache
def position(w, dots, phase):
    """C minus, cyclic invariants, and the singlet of at most one dotted pair."""
    assert charge(w) == phase
    z, a = reverse(w)
    orbit = [(w, 1), (z, -a)]
    assert dots in (0, 1)
    if dots:
        orbit += [(flip(j)[0], -b * flip(j)[1]) for j, b in orbit]
    orbit = [(k, b * c) for j, b in orbit for x in cyclic({j: 1}) for k, c in x.items()]
    k, u = min(orbit)
    return (None, 0) if (k, -u) in orbit else (k, u)


def project(v, dots, phase=1):
    out = Counter()
    for w, c in v.items():
        k, u = position(w, dots, phase)
        if u:
            out[k] += c * u
    return {k: b for k, b in out.items() if b}


@cache
def inputs(w, y, phase=1):
    d, p, m = w
    return tuple(
        k
        for i in range(3)
        for k in space((d, i, p, m), y)
        if charge(k) == phase and position(k, p * m, phase) == (k, 1)
    )


def split_at(w, h):
    return split(w, 4, None, 1) if h is None else split(w, 4, -1, h)


def triangle_at(w, h):
    return one(w, 4, None, 1) if h is None else one(w, 4, -1, h)


def value(col, h):
    # A scalar entry may have degree below the nominal degree of its column.
    if h is None:
        return col[-1]
    v = {}
    for j, a in enumerate(col):
        add(v, h**j, a)
    return v


def apply(v, f, h):
    z = {}
    for k, c in v.items():
        add(z, c, f(k, h))
    return z


def matrix(w, y, phase=1):
    d, p, m = w
    out = []
    for k in inputs(w, y, phase):
        a = split_at(k, 0)
        b = add(split_at(k, 1), -1, a)
        assert split_at(k, -2) == add(a.copy(), -2, b)
        q = [project(v, p * m, phase) for v in (a, b)]
        # Pure cubes are checked in their own chart, with the gauge part present.
        out.append((q, project(split_at(k, None), p * m, phase)))
    return out


def poly(x):
    return fmpq(x.numerator, x.denominator)


def diagonal(cols):
    """Unimodular polynomial elimination over Q[h]. No nonconstant division of a row."""
    keys = sorted({k for col in cols for block in col for k in block})
    m = [[fmpq_poly([poly(b.get(k, 0)) for b in col]) for k in keys] for col in cols]
    out = []
    while m and m[0]:
        options = ((i, j) for i, v in enumerate(m) for j, x in enumerate(v) if x)
        i, j = min(options, key=lambda a: m[a[0]][a[1]].degree(), default=(-1, -1))
        if i < 0:
            break
        m[0], m[i] = m[i], m[0]
        for v in m:
            v[0], v[j] = v[j], v[0]
        while any(v[0] for v in m[1:]) or any(m[0][1:]):
            for i, v in enumerate(m):
                if not i or not v[0]:
                    continue
                q, r = divmod(v[0], m[0][0])
                if q:
                    m[i] = [a - b * q for a, b in zip(v, m[0], strict=True)]
                assert m[i][0] == r
                if r:
                    m[i], m[0] = m[0], m[i]
            m = list(map(list, zip(*m, strict=True)))
        a = m[0][0]
        out.append(a / a.leading_coefficient())
        m = [v[1:] for v in m[1:]]
    return out


def test(name, rows, expected, exception=False):
    diag = diagonal([v for v, c in rows])
    factors = [x for x in diag if x.degree()]
    assert len(diag) == expected and factors == (
        [fmpq_poly([2, 1])] if exception else []
    ), (name, diag)
    direct = [rank([integral(value(v, h)) for v, c in rows]) for h in (-2, 0, 1)]
    direct.append(rank([integral(c) for v, c in rows]))
    assert direct == [expected - exception, expected, expected, expected], (
        name,
        direct,
    )
    print(
        name,
        "rank",
        expected,
        "nonconstant factors",
        [str(x) for x in factors],
        "at -2, 0, 1 and pure",
        direct,
    )


def permanent(v, dots, phase=1):
    p = project(v, dots, phase)
    return [p], p


def triangle_square(k):
    def at(h):
        return project(apply(split_at(k, h), triangle_at, h), 1)

    # The composition is at most quadratic. Verify a fourth value as well.
    a = at(0)
    b = add(at(1), -1, a)
    c = add(add(at(-1), -1, a), 1, b)
    c = {k: Fraction(x, 2) for k, x in c.items()}
    b = add(b, -1, c)
    q = [a, b, c]
    assert value(q, -2) == at(-2)
    return q, at(None)


def matrix_tests():
    for w, sizes, ranks in [
        ((6, 0, 0), (0, 2, 11, 19, 7), (0, 2, 9, 7)),
        ((3, 1, 1), (0, 4, 11, 3), (0, 4, 3)),
        ((3, 1, 0), (0, 2, 4), (0, 2)),
    ]:
        ns = tuple(len(inputs(w, y)) for y in range(2, sum(w) + 1))
        assert ns == sizes, (w, ns)
        print("Row", w, "dimensions from length two", sizes)
        for y, r in enumerate(ranks, 2):
            if r:
                test(f"Tree {w} from {y}", matrix(w, y), r, w == (6, 0, 0) and y == 5)
    rel = []
    for c in range(3):
        for v in trace_relations((6, c, 0, 0), 6, 4):
            if charge(next(iter(v))) == 1:
                rel.append(permanent(v, 0))
    assert rank([integral(p) for q, p in rel]) == 1
    test("Tree with four-colour identities", matrix((6, 0, 0), 5) + rel, 7)


def products():
    js = [column((1, v)) for v in ("XY", "ZZ")]
    g = column((1, "XL+"))
    k = [odd(column((1, "YZA"))), odd(column((-1, "XYB")))]
    for h in (0, 1, -2, None):
        assert not apply(value(k, h), split_at, h) and not apply(
            value(k, h), triangle_at, h
        )
    base = matrix((6, 0, 0), 4)
    pr = []
    for v in js:
        q = [project(multiply(t, v), 0) for t in k]
        pr.append((q, q[1]))
    o = leading("X", "Y", "X")
    u = permanent(o, 0)
    test("Incoming and undotted products", base + pr, 11)
    test("Adding the flavour variation", base + pr + [u], 12)
    # At h=-2 the restored current supplies one more product in this character.
    current = column((1, "XC"), (1, "YA"), (1, "ZB"))
    scalar = odd(column((1, "XYZ")))
    assert not apply(current, split_at, -2) and not apply(current, triangle_at, -2)
    assert not apply(scalar, split_at, -2) and not apply(scalar, triangle_at, -2)
    extra = permanent(multiply(current, scalar), 0)
    assert rank([integral(value(v, -2)) for v, c in base + pr + [u, extra]]) == 13
    print("At -2 including the current product", 13)
    base = matrix((3, 1, 1), 3)
    dr = [permanent(derivative({v: 1}, 2), 1) for v in inputs((3, 1, 0), 4)]
    p = [permanent(multiply(derivative(v, 2), g), 1) for v in js]
    test("Incoming and translations", base + dr, 6)
    test("Adding relative derivatives", base + dr + p, 8)


def triangle():
    matter = []
    gauge = []
    for v in inputs((6, 0, 0), 4):
        dst = gauge if any(i == 6 for t in v for i, _, _ in t) else matter
        dst.append(triangle_square(v))
    o = leading("X", "Y", "X")
    t = permanent(apply(o, triangle_at, 0), 1)
    test("Triangle on matter boundaries", matter, 2)
    test("Triangle including the flavour variation", matter + [t], 3)
    test("Triangle on all boundaries", matter + gauge, 3)


def run():
    matrix_tests()
    products()
    triangle()


if __name__ == "__main__":
    run()
