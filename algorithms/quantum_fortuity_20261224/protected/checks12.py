"""Checks without the order-nine reduction. All transpose-odd singlets."""

from couplings import add
from covariant import trace_basis, leading, correction, traceless
from fermat import loop
from leigh import space, trace_relations, derivative
from massey.konishi import anomaly
from operators import odd, curl
from pencil import triangle_at
from singlets import rotate
from traces18 import rank, integral, reverse, flip


def words(w, y):
    d, p, m = w
    return [v for i in range(3) for v in space((d, i, p, m), y)]


def projected(a, dots):
    return curl(odd(a)) if dots else odd(a)


def representatives(w, y):
    d, p, m = w
    out = []
    for k in words(w, y):
        if reverse(k)[0] < k or p * m and min(flip(k)[0], flip(reverse(k)[0])[0]) < k:
            continue
        if v := projected({k: 1}, p * m):
            out.append(v)
    assert rank(out) == len(out)
    return out


def relations(w, y, n):
    d, p, m = w
    return [
        integral(z)
        for i in range(3)
        for v in trace_relations((d, i, p, m), y, n)
        if (z := projected(v, p * m))
    ]


def identities():
    for w in [(6, 0, 0), (3, 1, 1), (3, 2, 0)]:
        assert not relations(w, 5, 4)
    cols = trace_basis()
    rel = relations((6, 0, 0), 6, 4)
    assert rank(cols) == rank(rel) == rank(cols + rel) == 10
    assert not relations((6, 0, 0), 6, 5)
    print(
        "Trace identities at length five, length six, length six at five colours",
        0,
        10,
        0,
    )
    # Dotted exchange alone does not project a weight with two pairs to spin zero.
    for w in [(0, 2, 2), (0, 2, 1)]:
        sizes = []
        for y in range(2, sum(w) + 1):
            v = [odd({k: 1}) for k in words(w, y)]
            assert rank(v) == rank([rotate(x, True) for x in v])
            sizes.append(rank(v))
        print("Pure ghost magnetic ranks equal raising ranks", w, sizes)
    return rel


def jacobian():
    src = words((6, 0, 0), 5)
    for k in src:
        assert (
            anomaly(k, 4)
            == triangle_at(k, None)
            == triangle_at(k, 0)
            == triangle_at(k, 1)
        )
        for n in (5, 8):
            assert anomaly(k, n) == loop(k, n)
    print(
        "Jacobian agrees with triangle at 4, 5, 8 on",
        len(src),
        "unprojected columns each.",
    )


def maps(n, h):
    from leigh import split
    from triangle import one

    q, r = (None, 1) if h is None else (-1, h)

    def d0(w):
        return split(w, n, q, r)

    def d1(w):
        return one(w, n, q, r)

    def image(v):
        out = {}
        for w, x in v.items():
            add(out, x, d0(w))
            add(out, x, d1(w))
        return out

    return image


def whole(rel):
    a, b = (6, 0, 0), (3, 1, 1)
    before = representatives(a, 4) + representatives(b, 3)
    src = representatives(a, 5) + representatives(b, 4)
    target = representatives(a, 6) + representatives(b, 5)
    assert [len(v) for v in (before, src, target)] == [136, 270, 94]
    dr = [integral(curl(derivative(v, 2))) for v in representatives((3, 1, 0), 4)]
    v = traceless(leading)
    c = traceless(correction)
    for n, h in ((4, 0), (4, -2), (4, 1), (4, 2), (4, None), (5, 0), (5, 2), (5, None)):
        image = maps(n, h)
        inc = [image(z) for z in before]
        assert not any(image(z) for z in inc)
        assert all(not image(z) for z in target)
        cols = [integral(image(z)) for z in src]
        inc = list(map(integral, inc))
        assert rank(inc) == 117 and rank(inc + dr) == 136
        r = rank(cols)
        g = 6 if h in (0, -2) else 8
        assert r == 83 + g
        row = [270 - 117 - r, 94 - r]
        if n == 4:
            assert rank(cols + rel) == 93
            row += [270 - 117 - (93 - 10), 94 - 93]
            z = [add(x.copy(), 1, y) for x, y in zip(v, c, strict=True)]
            ob = [integral(image(x)) for x in z]
            assert rank(ob) == g and rank(rel + ob) == 10
            assert row[2:] == [70, 1]
        print(
            "All characters",
            n,
            h,
            "universal fermions, bosons then finite when applicable",
            row,
        )


def run():
    rel = identities()
    jacobian()
    whole(rel)


if __name__ == "__main__":
    run()
