"""Finish the two source counts at the sum of cubes by discrete flavour symmetry."""

from fermat import (
    W,
    Y,
    W0,
    W1,
    basis,
    identities,
    tree,
    loop,
    universal,
    action,
    add,
    character,
)
from leigh import matrix, derivative, space
from singlets import products
from cayley import collect

PHASES = ((0, 2, 2), (2, 1, 1))


def extra(phase):
    if phase == PHASES[0]:
        a = [
            (1, "YBZBZ"),
            (-1, "YBZ ZB"),
            (1, "YZB ZB"),
            (-1, "YZBBZ"),
            (1, "YBZZB"),
            (1, "YZ ZBB"),
            (1, "YZBZB"),
        ]
        t = str.maketrans("YBZC", "ZCYB")
        return [collect(a), collect([(x, s.translate(t)) for x, s in a])]
    return [
        collect(
            [
                (1, "XAZ YA"),
                (-1, "XAYZA"),
                (-1, "XZAYA"),
                (-1, "XAZYA"),
                (1, "XYAAZ"),
                (-1, "XZ YAA"),
                (-1, "XAZAY"),
                (-1, "XZA YA"),
                (1, "XZAAY"),
                (-1, "XY ZAA"),
                (1, "XAY ZA"),
                (-1, "XYAZA"),
                (-1, "XAYAZ"),
                (-1, "XYA ZA"),
            ]
        )
    ]


def rank(n, phase):
    def section(w, y):
        v = basis(w, y, phase)
        o = basis(w, y + 1, phase)
        inc = identities(w, y, n, phase) + [tree(t, n) for t in basis(w, y - 1, phase)]
        rs = identities(w, y + 1, n, phase)
        cols = [tree(t, n) for t in v]
        rk = matrix(v, inc).rank()
        dim = len(v) - rk - matrix(o, rs + cols).rank() + matrix(o, rs).rank()
        z = universal(cols, o)
        k = [{v[i]: x for i, x in c.items()} for c in z]
        pr = products(w, y, n, phase)

        def gain(data):
            return matrix(v, inc + data).rank() - rk

        if w == W0:
            tr = [derivative({t: 1}, 1) for t in basis((4, 0, 0, 0), 4, phase)]
            assert gain(k) == gain(pr + tr) == dim
        elif w == W[0]:
            pred = ["YBB ZZ", "ZCC YY"] if phase == PHASES[0] else ["XAA YZ"]
            known = [collect([(1, p)]) for p in pred]
            assert gain(pr + known + k) == gain(known) == len(known)
            if n == 4:
                assert gain(k + extra(phase)) == dim
        else:
            assert gain(k) == dim
        return dim, gain(pr), inc, rs, cols

    assert all(
        not basis(w, j, phase) for w in [W1, W[2], (1, 0, 3, 1)] for j in range(2, 6)
    )
    u, p, _, _, _ = section(W0, 4)
    top, pt, inc0, rs0, d0 = section(W[0], 5)
    m, r, inc1, rs1, d1 = section(W[1], 4)
    h, s, _, _, _ = section((4, 0, 2, 0), 4)
    v0 = basis(W[0], 5, phase)
    v1 = basis(W[1], 4, phase)
    v = v0 + v1
    o = basis(W[0], 6, phase) + basis(W[1], 5, phase)
    b = identities(W[0], 5, n, phase) + identities(W[1], 4, n, phase)
    incoming = [
        tree(t, n) | loop(t, n) for t in basis(W[0], 4, phase) + basis(W[1], 3, phase)
    ]
    assert matrix(v, b + incoming).rank() == matrix(v, inc0 + inc1).rank()
    assert all(not add(action(x, n, tree), 1, action(x, n, loop)) for x in incoming)
    rs = rs0 + rs1
    df = [tree(t, n) | loop(t, n) for t in v]
    rk = matrix(o, rs + df).rank()
    first = rk - matrix(o, rs + d0 + d1).rank()
    univ = matrix(o, df).rank()
    assert univ == matrix(o, d0 + d1).rank()
    if n == 4:
        z = [action(x, n, tree) | action(x, n, loop) for x in extra(phase)]
        assert all(character(t) == phase for x in extra(phase) for t in x)
        assert matrix(o, rs + d1 + z).rank() == matrix(o, rs + d1).rank()
    result = (u, p, top, pt, m, h, r, s, first)
    expected = {
        (0, 2, 2): [
            (3, 3, 2, 2, 6, 5, 6, 5, 0),
            (4, 3, 4, 2, 7, 6, 6, 5, 0),
            (4, 3, 2, 2, 7, 6, 6, 5, 0),
        ],
        (2, 1, 1): [
            (4, 4, 2, 1, 8, 6, 8, 6, 1),
            (5, 4, 2, 1, 9, 7, 8, 6, 0),
            (5, 4, 1, 1, 9, 7, 8, 6, 0),
        ],
    }
    assert result == expected[phase][min(n, 5) - 3]
    print(
        phase,
        n,
        "level 11 and products, undotted and products, magnetic counts and products, first",
        result,
    )
    return u, top + m - h, first, pt + r - s


def main():
    # The three phases are disjoint and exhaustive at cyclic charge zero.
    for w, y in [
        (W0, 4),
        (W1, 3),
        *zip(W, Y, strict=True),
        ((4, 0, 2, 0), 4),
        ((1, 0, 3, 1), 3),
    ]:
        for j in range(y - 1, y + 2):
            assert len(space(w, j)) == sum(
                len(basis(w, j, t)) for t in [(1, 0, 0), *PHASES]
            )
    for n in range(3, 7):
        a, b = map(lambda t: rank(n, t), PHASES)
        # Add the (1,0,0) multiplicities checked in fermat.py and singlets.py.
        j, k, c, d = {3: (4, 10, 2, 0), 4: (10, 19, 3, 1)}.get(n, (7, 10, 1, 1))
        j += a[0] + b[0]
        k += a[1] + b[1]
        c += a[2] + b[2]
        stable = 8 + a[3] + b[3]
        total = tuple(3 * t for t in (j, j - (n == 4), k, k - c, k - c - d, stable))
        assert total == {3: (33, 33, 51, 42, 42, 42), 4: (57, 54, 84, 75, 72, 42)}.get(
            n, (48, 48, 48, 45, 42, 42)
        )
        print(
            n,
            "all flavours, 11 first and final, 14 first second final and extendible",
            total,
        )


if __name__ == "__main__":
    main()
