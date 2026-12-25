"""An independent two-commutator formula and the full large-colour test."""

from fractions import Fraction
from math import lcm
from couplings import add
from fermat import action, tree, loop, basis, identities
from leigh import multiply, normal, space
from short_pairs import S, doublet_pair, gain, scalar, words
from traces18 import integral, echelon, eliminate


def anomaly(w, n):
    """Trace of the two adjoint actions composed with a matrix derivative."""
    out = {}
    ((i, j, k),) = [
        (i, j, k - 3)
        for i, t in enumerate(w)
        for j, (k, p, m) in enumerate(t)
        if k >= 3
    ]
    assert all(not p + m and h < 6 for t in w for h, p, m in t)
    mat = w[i][j + 1 :] + w[i][:j]
    left = ((7, 0, 1),)
    right = ((7, 1, 0),)
    for a, tr in enumerate(w):
        rest = tuple(t for b, t in enumerate(w) if b not in (i, a))

        def term(c, *terms):
            if any(len(t) == 1 for t in terms):
                return
            key, s = normal(rest + tuple(t for t in terms if t))
            if s:
                add(out, c * s * n ** terms.count(()), {key: 1})

        for b, (f, p, m) in enumerate(mat if i == a else tr):
            if f != k:
                continue
            for l1, l2, r in ((left, right, 1), (right, left, -1)):
                if i == a:
                    # The derivative acts by left and right multiplication.
                    u, v = mat[:b], mat[b + 1 :]
                    term(r, l1 + l2 + u, v)
                    term(r, u, v + l1 + l2)
                    term(-2 * r, l1 + u, v + l2)
                else:
                    # A rank-one endomorphism from differentiating a second trace.
                    v = tr[b + 1 :] + tr[:b]
                    term(r, l1 + l2 + mat + v)
                    term(r, mat + l1 + l2 + v)
                    term(-2 * r, l1 + mat + l2 + v)
    return out


def partner(j):
    """At most five output letters, so only n=4 needs finite identities."""
    ph = (2 - j, j, 0)
    w = (5, j, 0, 0)
    t = (2, j, 1, 1)
    src = basis(w, 4, ph)
    lower = basis(t, 3, ph)
    targets = [multiply(scalar(0, j), S), doublet_pair(0, j)]
    field = echelon([integral(tree(v, 4)) for v in lower])
    assert gain(field, targets) == 2

    # All universal first images in the colour-weighted basis are spanned
    # by those at 4 and 8. Check the target rank modulo this larger span.
    pivots = {}
    solutions = []
    for i, v in enumerate(src):
        x = tree(v, 4)
        z = eliminate(
            pivots, integral(x), {i: lcm(*(c.denominator for c in x.values()))}
        )
        if z:
            solutions.append({src[k]: r for k, r in z.items()})
    images = []
    for n in (4, 8):
        for x in solutions:
            y = {v: Fraction(4, n) ** len(v) * r for v, r in x.items()}
            assert not action(y, n, tree)
            images.append(
                {
                    v: Fraction(n, 4) ** (len(v) - 1) * r
                    for v, r in action(y, n, loop).items()
                }
            )
    assert gain(field, images) == j and gain(field, images + targets) == j + 2
    # Independent finite block including constraints in the input variation.
    for n in (4, 5):
        relations = identities(w, 5, n, ph)
        diagonal = list(map(integral, relations + [tree(v, n) for v in lower]))
        fixed = echelon(diagonal + [integral(tree(v, n)) for v in src])
        first = echelon(diagonal + [integral(tree(v, n) | loop(v, n)) for v in src])
        assert len(first) - len(fixed) == j + 2 * (n == 4)
        assert gain(first, targets) == 2 * (n != 4)
    print(
        "Scalar pair",
        ph,
        "input columns",
        len(src),
        "weighted image",
        j,
        "joint target gains at four / before identities",
        0,
        2,
    )


def check():
    total = 0
    for n in (4, 5, 8):
        for c in range(3):
            for v in space((5, c, 0, 0), 4):
                assert anomaly(v, n) == loop(v, n)
                total += 1
        k = words((1, "XA"))
        assert action(k, n, loop) == {w: 4 * n * s for w, s in S.items()}
    print("Independent commutator checks", total)
    partner(0)
    partner(1)
