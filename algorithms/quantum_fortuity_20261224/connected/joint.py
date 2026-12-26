"""Simultaneous product, large-rank and nested classes in the connected theory."""

from fractions import Fraction
from math import lcm

from channel import block, orbit, split_images, translations
from columns import level18
from contour import nested, product, references

from census import clear
from composites.classify import projected
from fermat import character
from products18 import pairs
from short_pairs import gain
from traces18 import echelon, eliminate, integral
from twined import PHASES


def phase(v):
    ph = {character(w) for w in v}
    dots = {sum(q for t in w for i, q, m in t) for w in v}
    assert len(ph) == len(dots) == 1
    return PHASES.index(next(iter(ph))), next(iter(dots))


def dual(before, cols):
    # A carried row yields the three coefficients on every vector in this
    # sixteen-dimensional primary projection, in the stated order.
    base = echelon(before)
    for j, c in enumerate(cols):
        assert (
            eliminate(base, integral(c), {j: lcm(*(q.denominator for q in c.values()))})
            is None
        )

    def coefficient(z):
        w = eliminate(
            base, integral(z), {-1: lcm(*(q.denominator for q in z.values()))}
        )
        assert w is not None and w[-1]
        return tuple(Fraction(-w.get(j, 0), w[-1]) for j in range(3))

    return coefficient


def test(i, groups):
    prev, b = block(i, 5)
    lo, inc = block(i, 6)
    r, m = block(i, 7)
    for (_, u), (v, _) in zip(prev, lo, strict=True):
        assert u.v == v.v
    for (_, u), (v, _) in zip(lo, r, strict=True):
        assert u.v == v.v
    result = []
    for p, (u, _) in enumerate(lo):
        for f in (False, True):
            den = echelon(split_images(u, b, p, f))
            q = projected(lo, inc, p, p, f)
            h = (2, 2, 0)[i] if p == 2 else 0
            assert (
                gain(den, q)
                == gain(den, q + translations(u, 6, p, f))
                == gain(den, translations(u, 6, p, f))
                == h
            )
    for p, (u, _) in enumerate(r):
        a = projected(r, m, p, max(2, p))
        z = projected(r, m, p, 3, True)
        bd = split_images(u, inc, p, True) + translations(u, 7, p)
        hbd = split_images(u, inc, p, False) + translations(u, 7, p, False)
        large = echelon(hbd)
        finite = echelon(bd)

        def select(row):
            return [integral(u.proj(x)) for x in row if phase(x) == (i, p)]

        high, first, last, one, spheres = map(select, groups)
        stable = high + one
        allprod = high + first + last
        both = stable + first + last
        allowed = both + spheres
        assert (
            len(stable)
            == gain(large, stable)
            == gain(large, a)
            == gain(large, a + stable)
        )
        # An upper bound for physical directions needs only the first
        # necessary equation on the finite side. For p>=2 tree suffices.
        ceiling = projected(r, m, p, p + int(p < 2), True)
        assert gain(finite, ceiling + z) == gain(finite, z)
        assert gain(finite, allowed) == len(allowed)
        assert gain(finite, z + allowed) == gain(finite, z)
        assert gain(finite, a + allprod + spheres) == len(allowed)
        assert gain(finite, a + allprod) == len(both)
        if p <= 1:
            generated = [integral(u.reduce(x)) for x in pairs(u.old, p, 2)]
            assert (
                gain(finite, generated)
                == gain(finite, generated + allprod)
                == len(allprod)
            )
        if i == 1 and p == 0:
            x = u.proj(product())
            assert not gain(echelon(bd + high + first), [x])
            assert gain(echelon(bd + stable), [x]) == 1
            coefficient = dual(bd + both, list(map(u.proj, nested())))
            ref = [coefficient(u.proj(v)) for v in references()]
            assert ref == [
                (Fraction(-1, 64), Fraction(-1, 192), 0),
                (Fraction(-33, 1280), Fraction(-49, 3840), 0),
                (Fraction(-1, 48), 0, 0),
            ]
            print("Coordinates of R M and T in the three nested columns", ref)
        result.append(
            (gain(finite, z), len(high), len(one), len(first), len(last), len(spheres))
        )
    print(PHASES[i], result, flush=True)
    clear()
    orbit.cache_clear()
    return result


def run():
    high, first, last, one = level18()
    data = [high, first, last, [one], nested()]
    for i, ref in enumerate(
        [
            [(9, 3, 0, 4, 1, 0), (5, 2, 0, 0, 1, 0)],
            [(16, 6, 1, 4, 2, 3), (4, 2, 0, 0, 1, 0)],
            [(7, 3, 0, 1, 1, 0), (0, 0, 0, 0, 0, 0)],
        ]
    ):
        assert test(i, data) == ref + [(0,) * 6] * 2
    print("All incoming t=3 classes are translations at both ranks.")
