"""Free matter residues and the separated operators. See OPERATORS.md."""

from collections import Counter
from fractions import Fraction

from birth import cyclic, substitute
from fermat import action, character, scaled, tree
from leigh import ferm, multiply, normal, odd
from partners18 import flavour_sum, middle_square, single_trace
from short_pairs import M, parity, plus, words
from singlets import five, single


def conjugate(v, sign):
    return scaled(2, parity(v, sign))


def symmetric(v):
    return flavour_sum(v, 1)


def exchange(v):
    return substitute(v, (0, 2, 1))


def residue(v, u):
    """First entry has one dual. Its action has even parity."""
    slots = [[] for _ in range(6)]
    for w, c in v.items():
        assert sum(i >= 3 for t in w for i, p, m in t) == 1
        for n, t in enumerate(w):
            for j, (i, p, m) in enumerate(t):
                assert not p + m and i < 6
                cut = t[j + 1 :] + t[:j]
                other = w[:n] + w[n + 1 :]
                # Vary at a dual for the scalar slot, at a scalar for minus
                # the dual slot. Project each variation to traceless matrices.
                x = c if i >= 3 else -c
                slots[(i + 3) % 6].extend(
                    [
                        (x, cut, other),
                        (-Fraction(x, 4), (), other + (cut,)),
                    ]
                )
    ans = Counter()
    for w, c in u.items():
        for n, t in enumerate(w):
            for j, (i, p, m) in enumerate(t):
                assert not p + m and i < 6
                for x, insert, other in slots[i]:
                    # Move the extra traces past the tail of this trace only.
                    s = (-1) ** (odd(t[j + 1 :]) * sum(odd(z) for z in other))
                    y = t[:j] + insert + t[j + 1 :]
                    a, b = normal(w[:n] + (y,) + other + w[n + 1 :])
                    if b:
                        ans[a] += x * c * s * b
    return {k: x for k, x in ans.items() if x}


def by_u(v, i):
    """Same column, computed by moving the U contour to the other input."""
    out = Counter()
    a, b = (i, 0, 0), (i + 3, 0, 0)
    terms = {a: [(1, (b, a)), (-1, (a, b))], b: [(1, (b, b))]}
    for w, c in v.items():
        sign = 1
        for n, t in enumerate(w):
            for j, r in enumerate(t):
                for x, pair in terms.get(r, []):
                    z, s = normal(w[:n] + (t[:j] + pair + t[j + 1 :],) + w[n + 1 :])
                    if s:
                        out[z] += x * s * c * sign
                if ferm[r[0]]:
                    sign = -sign
    return {k: c for k, c in out.items() if c}


# In these rational trace columns every dual carries the original factor i.
V0 = words(
    (3, "YC ZZ"),
    (4, "YZ ZC"),
    (-4, "YZ YB"),
    (-3, "YY ZB"),
    (12, "YYZB"),
    (-12, "YZZC"),
)
V = conjugate(V0, 1)
K = words((1, "XAYZ"), (-1, "XYZA"), (1, "XZYA"), (-1, "XAZY"))
D = scaled(2, plus(M(0, 0, 2), -1, M(0, 0, 1)))
U = words((1, "XAA"))
W = words((1, "XBY"), (-1, "XYB"))
YZ = words((1, "YZ"))
XY = words((1, "XY"))


def intermediate():
    u_y = cyclic(U)[1]
    return plus(residue(cyclic(V)[2], u_y), 8, multiply(XY, u_y))


def product():
    v = plus(multiply(V, W), -2, multiply(intermediate(), YZ))
    return scaled(Fraction(1, 2), symmetric(v))


def nested():
    v = residue(V, cyclic(U)[1])
    return [
        symmetric(residue(cyclic(K)[2], v)),
        symmetric(residue(K, residue(D, U))),
        symmetric(residue(cyclic(V)[2], v)),
    ]


def references():
    r = {}
    for v in cyclic(multiply(single, YZ)):
        r = plus(r, 1, v)
    return r, middle_square(), single_trace(-1)


def run():
    for v in (V, K, D):
        assert exchange(v) == scaled(-1, v)
        assert parity(v, 1) == v
        for t in cyclic(v):
            for j, u in enumerate(cyclic(U)):
                assert residue(t, u) == by_u(t, j)
    assert parity(U, -1) == U and parity(W, -1) == W
    assert not action(K, 4, tree) and not action(W, 4, tree)
    f = five()[0][0]
    assert intermediate() == conjugate(f, -1)
    x = product()
    assert x == parity(symmetric(plus(multiply(V0, W), -2, multiply(f, YZ))), -1)
    # Only these exchange projections can enter the full flavour sum.
    g = intermediate()
    assert scaled(4, x) == symmetric(
        plus(
            multiply(V, plus(W, -1, exchange(W))),
            -2,
            multiply(plus(g, 1, exchange(g)), YZ),
        )
    )
    cols = [x, *nested()]
    for z in cols:
        assert {character(w) for w in z} == {(1, 1, 1)}
        assert symmetric(z) == scaled(6, z) and parity(z, -1) == z
    print("Free residues in both orders", 27, "intermediate words", len(intermediate()))
    print("Product and three nested sums, trace terms", list(map(len, cols)))
