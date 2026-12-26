"""Three-colour first obstruction at 68. Check the square root and its inverse."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product

from check import coefficient, weight
from components import clean, exterior, multiply, normal, odd, sign


def times(left, right):
    # First entry is the Laurent exponent of the first diagonal scalar.
    ans = Counter()
    for (i, v), c in left.items():
        for (j, w), f in right.items():
            word, s = normal(v + w)
            if s:
                ans[i + j, word] += s * c * f
    return clean(ans)


def unit(i=0, w=()):
    return {(i, w): 1}


def parts(k):
    # Divided jets, each dotted order at most one, exterior bits 2 and 4.
    for i in range(k + 1):
        if not i & ~k:
            yield i, k - i


@cache
def root(k):
    """Coefficient of a with a^2 = S. The S jets have the first bit set."""
    if not k:
        return unit(1)
    ans = Counter({(-1, (k + 1,)): Fraction(1, 2)})
    for i, j in parts(k):
        if i and j:
            s = sign((i & 7).bit_count() * (j & 7).bit_count())
            s *= exterior(i & 7, j & 7)
            for (d, v), c in times(root(i), root(j)).items():
                ans[d - 1, v] -= Fraction(s, 2) * c
    return clean(ans)


@cache
def chart(k):
    if k & 1:
        return root(k - 1)
    # Y = g a. In particular g_0 is present even on a relative input.
    ans = Counter()
    for i, j in parts(k):
        s = sign(odd(i) * (j & 7).bit_count()) * exterior(i & 7, j & 7)
        for key, c in times(unit(w=(i,)), root(j)).items():
            ans[key] += s * c
    return clean(ans)


def substitute(z):
    out = Counter()
    for w, c in z.items():
        v = {(0, ()): c}
        for k in w:
            v = times(v, chart(k))
        out.update(v)
    return clean(out)


# Reverse test. Use geometric series for 1/a and direct multiplication for S.
# Retain the diagonal ghost to check its cancellation independently.
JETS = tuple(
    2 * i + 4 * j + 8 * p + 32 * q for i, j, p, q in product(range(2), repeat=4)
)


def jet_product(left, right):
    out = {k: Counter() for k in JETS}
    for i, X in left.items():
        for j, Y in right.items():
            if i & j:
                continue
            for (n, u), c in X.items():
                # Move the second exterior monomial past the first coefficient.
                s = sign(sum(odd(t) for t in u) * (j & 7).bit_count())
                if i & 4 and j & 2:
                    s = -s
                for (d, v), b in Y.items():
                    w, h = normal(u + v)
                    if h:
                        out[i + j][n + d, w] += c * b * s * h
    return {k: clean(x) for k, x in out.items() if clean(x)}


def inverse():
    x = {k: unit(w=(k + 1,)) if k else unit(1) for k in JETS}
    y = {k: unit(w=(k,)) for k in JETS}
    S = jet_product(x, x)
    a = {0: unit(-1)}
    u = {k: {(-1, (k + 1,)): -1} for k in JETS if k}
    power = a
    for _ in range(4):
        power = jet_product(u, power)
        for k, v in power.items():
            r = Counter(a.get(k, {}))
            r.update(v)
            a[k] = clean(r)
    assert jet_product(x, a) == {0: unit()}
    g = jet_product(y, a)
    return {**g, **{k + 1: v for k, v in S.items()}}


def back(z, f):
    out = Counter()
    for (n, w), c in z.items():
        v = {(n, ()): c}
        for k in w:
            v = times(v, f[k])
        out.update(v)
    return clean(out)


def bare(degree):
    d = (8, 32)
    return (
        (1,) * degree + (3, 5, 6) + (7,) * (degree + 1) + d,
        (1,) * degree + (3, 4) + (7,) * (degree + 2) + d,
        (1,) * degree + (2, 5) + (7,) * (degree + 2) + d,
        (1,) * (degree + 1) + (6,) + (7,) * (degree + 2) + d,
    )


def check_chart():
    z = coefficient()
    f = inverse()
    for k in JETS:
        for i in (k, k + 1):
            assert back(chart(i), f) == (unit(1) if i == 1 else unit(w=(i,)))
    print("Independent inverse, all letters including constant ghost", 2 * len(JETS))
    w = {(1, 7): 2, (3, 5): -2}
    assert substitute(w) == unit(w=(7,))
    orig = substitute(z)
    assert Counter(n for n, _ in orig) == {0: 28, 2: 15, 4: 2}
    for degree in range(5):
        assert all(
            weight(u) == (3 + 2 * degree, 3 + degree, 3 + degree, 1, 1) for u in z
        )
        val = substitute(z)
        assert val == times(orig, unit(w=(7,) * degree))
        original = {
            (u.count(1), tuple(k for k in u if k != 1)): v for u, v in z.items()
        }
        assert back(val, f) == original and len(original) == len(z)
        a, b, c, d = (z[v] for v in bare(degree))
        paired = a + b - c + (degree + 1) * d
        assert paired == 1280 * 2**degree
        print(
            "Power, diagonal, regular terms, four-entry pairing",
            degree,
            len(z),
            len(val),
            paired,
        )
        z = multiply(w, z)


def products():
    from fifteen import cube, dressed
    from products import state, odd_basis, table
    from flint import fmpz_mat, fmpq_mat
    from cone import polar

    big = [state(v) for v in odd_basis(8) if not v[0]]
    H = table(1)
    earlier = H((14, 4, 4, 14))
    H.cache_clear()
    u = {((1,) * 6, (1,) * 4, 0): 1}
    v = {((1,) * 7 + (7,), (1,) * 3, 0): 1}
    T = earlier + [u, v]
    assert len(earlier) == 88 and set().union(*T) == set(big)
    A = fmpz_mat([[z.get(w, 0) for w in big] for z in T])
    det = int(A.det())
    assert len(big) == len(T) == 90 and abs(det) == 2**454 * 3**471
    print("Products with the two block columns, absolute determinant 2^454 * 3^471")
    # dressed() uses L3 L2 Tr, so undo 3^4 to recover D3^4.
    z = cube(dressed({((1, 1), (), 0): 1}))
    B = fmpq_mat([[z.get(w, 0) for w in big]])
    C = B * fmpq_mat(A).inv() / 81
    assert 81 * C * fmpq_mat(A) == B
    assert (C[0, 88], C[0, 89]) == (189, 648)
    print("Coefficients of t^6 w^4 and t^7 f_c w^3 modulo products", C[0, 88], C[0, 89])
    size, values = polar(8)
    assert size == 396 and dict(values)[6, 3645] == 28
    print("Polarized at 72, weight block dimension, determinant, multiplicity", values)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    check_chart()
    products()
