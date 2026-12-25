"""One fixed four-colour leading column and every allowed universal correction."""

from census import clear
from composites.classify import projected
from couplings import P, T, add
from fermat import action, loop, scaled, tree
from leigh import multiply
from ordered18 import stacked
from partners18 import bracket, curl, jet
from products18 import pairs
from short_pairs import gain, plus
from traces18 import WIDTH, echelon, eliminate, integral, shift

from channel import block, orbit, split_images, translations
from contour import YZ, nested, product, references, symmetric


def target():
    terms = [
        multiply(P, YZ),
        multiply(T, YZ),
        curl(jet("L-L+"), "XYZ", False),
        curl(jet("L-L+"), "XYZ", True),
        curl(bracket("X"), "YZ", True),
        curl(bracket("XY"), "Z", False),
    ]
    z = {}
    for c, v in zip((40, 360, 640, -128, -192, 2112), terms, strict=True):
        add(z, c, v)
    z = symmetric(z)
    assert not action(z, 4, tree) and not action(z, 4, loop)
    return z, [symmetric(v) for v in terms]


def equations(r, m, den, x, z):
    # Last coordinate row fixes the initial class modulo all finite
    # identities and boundaries. No identity is allowed on a universal output.
    mat = {}
    for p, (u, t) in enumerate(r[:3]):
        for h in t.spin:
            eliminate(mat, shift(h, p))
        for j, (a, b) in enumerate(m[p]):
            v = shift(a, p)
            if p < 2:
                v.update(shift(b, p + 1))
            if not p:
                v[3 * WIDTH + j] = 1
            eliminate(mat, integral(v))
    for y in den:
        eliminate(mat, shift(y, 3))
    rhs = shift(x, 3)
    assert not gain(mat, [rhs | shift(z, 2)])
    assert gain(mat, [rhs]) == 1
    for y in r[2][1].rel:
        eliminate(mat, shift(y, 2))
    assert gain(mat, [rhs]) == 1


def run():
    r, m = block(1, 7)
    _, inc = block(1, 6)
    u, t = r[0][0], r[2][1]
    x = u.proj(product())
    a, b, c = map(u.proj, nested())
    R, M, S = map(u.proj, references())
    den = split_images(u, inc, 0, True)
    base = echelon(den)
    levels = [projected(r, m, 0, j) for j in range(4)]
    prod = [integral(u.reduce(v)) for v in pairs(u.old, 0, 2)]
    finite = echelon(den + projected(r, m, 0, 3, True))
    assert len(finite) - len(base) == 16
    assert not gain(finite, [a, b, c, x, R, M, S] + prod)
    assert gain(base, [x, a, b, c, R, M, S]) == 7
    assert gain(base, prod) == 12
    assert not gain(echelon(den + prod), [x])
    print("Undotted finite survivors", 16, "proper products", 12)
    for j, ext in enumerate(levels):
        before = echelon(den + ext)
        after = echelon(den + ext + prod)
        d = (
            len(before) - len(base),
            gain(before, [x]),
            gain(before, [a, b, c, x]),
            len(after) - len(base),
            gain(after, [a, b, c]),
            gain(after, [R, M, S]),
        )
        assert d == ((10, 0, 3, 15, 1, 0) if j < 2 else (7, 1, 4, 13, 3, 2))
        print(
            "Through order",
            j,
            "extension, x, four columns, with products, nested, R M T",
            d,
        )
        if j >= 2:
            v = plus(plus(plus(scaled(7, x), -240, M), -144, S), 588, R)
            assert gain(base, [v]) == 1 and not gain(before, [v])
            assert gain(before, [x, R, M, S]) == 3
            assert not gain(after, [plus(a, 48, S), plus(plus(b, 3, a), 192, R)])
            assert gain(after, [a, b, c, R, M, S]) == 3
        else:
            assert not gain(after, [a, b])
            assert gain(after, [c]) == 1
    z, h = target()
    shapes = [shift(t.proj(y), 2) for y in h]
    tv = t.proj(z)
    equations(r, m, den, x, tv)
    dims = []
    for finite in (False, True):
        for lo in (2, 1):
            den = stacked(r, m, lo, 2, finite)[2]
            with_derivatives = den.copy()
            for v in translations(t, 8, 2, finite):
                eliminate(with_derivatives, shift(v, 2))
            v = shift(tv, 2)
            dims.append(
                (gain(den, shapes), gain(den, [v]), gain(with_derivatives, [v]))
            )
    assert dims == [(6, 1, 1), (6, 1, 1), (6, 1, 1), (0, 0, 0)]
    print(
        "Partner basis, named partner, also modulo translations. Tree and first, U then F",
        dims,
    )
    print(
        "Fixed initial class plus prescribed second residual solved. Zero residual fails even with last identities."
    )
    clear()
    orbit.cache_clear()
