"""Complete SU(4) sum-of-cubes comparison at (8,1,0), including all right singlets."""

from fermat import basis, tree
from leigh import space, words, cyclic, trace_relations
from ordered18 import (
    spaces,
    row,
    matrices,
    variation,
    regular,
    stacked,
    incoming,
    obstruction,
)
from partners18 import check
from products18 import leading, tail, lower_counts
from traces18 import (
    echelon,
    integral,
    eliminate,
    shift,
    WIDTH,
    reverse,
    flip,
    project,
    divide,
)
from triangle import one
from twined import PHASES

# Number of finite undotted leading classes, numbers outside after the
# successive extension tests, and the same numbers modulo actual products.
LEADING = {
    -1: [
        (42, (30, 30, 30, 30), (6, 6, 6, 6)),
        (54, (28, 30, 35), (9, 9, 13)),
        (27, (18, 18), (9, 9)),
        (40, (25, 26, 27), (8, 8, 9)),
    ],
    1: [
        (0, (0, 0, 0, 0), (0, 0, 0, 0)),
        (5, (1, 3, 4), (0, 2, 3)),
        (0, (0, 0), (0, 0)),
        (0, (0, 0, 0), (0, 0, 0)),
    ],
}
# Outgoing ranks on universal words, four-colour operators and identities.
RANKS = {
    -1: [(1633, 1246, 335), (1956, 1551, 346), (1294, 1045, 231), (1629, 1283, 304)],
    1: [(1526, 1185, 341), (1860, 1502, 351), (1364, 1071, 293), (1586, 1256, 329)],
}


def identities(rows, matrix):
    pivots = {}
    initial = 0
    for j in range(3, -1, -1):
        u, t = rows[j]
        for v in t.spin:
            assert eliminate(pivots, shift(v, j)) is None
            initial += 1
        for v in u.rel:
            eliminate(pivots, obstruction(matrix, j, v))
    return len(pivots) - initial


def one_sector(sign, index):
    ph = PHASES[index]
    rows = spaces(sign, ph, 7)
    matrix = matrices(rows)
    change = variation(rows, matrix)
    u = rows[0][0]
    cap = max(p for p in range(4) if rows[p][1].n)
    ancestors = []
    checks = []
    for j in range(cap + 1):
        ru, kernel, pivots = stacked(rows, matrix, hi=j, carry="all")
        checks.append(regular(change, j, kernel, pivots))
        ancestors.append(
            [v for z in kernel if (v := {i: x for i, x in z.items() if i < WIDTH})]
        )
    rf, z, _ = stacked(rows, matrix, finite=True, carry="top")
    ri = identities(rows, matrix)
    assert (ru, rf, ri) == RANKS[sign][index]
    outside = ru - rf - ri
    number = check(rows, matrix, ru, rf)
    lower = spaces(sign, ph, 6)
    inc, direct = incoming(lower, matrices(lower), rows, matrix)
    stable = sum(v.n for v, t in rows) - ru - inc[0]
    final = sum(v.fin for v, t in rows) - rf - inc[1]
    assert 0 <= final - outside <= stable
    print(
        "C",
        sign,
        ph,
        "pencil",
        checks,
        "out",
        ru,
        rf,
        ri,
        "incoming",
        inc,
        "direct",
        direct,
        "second pairs",
        number,
        "states",
        stable,
        final,
        final - outside,
        outside,
        flush=True,
    )
    base = echelon(
        u.rel + [integral(u.proj(tree(w, 4))) for w in basis(u.weight, 6, ph)]
    )
    h, a, b = leading(LEADING[sign][index], u, base, z, ancestors)
    t2, d2, m2 = tail(rows, matrix, 2)
    t1, d1, m1 = tail(rows, matrix, 1)
    assert t2 == ri and t1 - t2 == d2 and not m2
    rest = outside - a[-1] - d2 - d1 - m1
    assert rest >= 0
    print(
        "Undotted",
        h,
        a,
        b,
        "remaining derivative, product, primitive",
        d2,
        d1,
        m1,
        rest,
        flush=True,
    )
    return (
        stable,
        final,
        final - outside,
        outside,
        h,
        a[-1],
        b[-1],
        d1 + d2,
        m1,
        rest,
        a[0],
        a[1] - a[0],
        a[-1] - a[1],
        b[0],
        b[1] - b[0],
        b[-1] - b[1],
        *direct,
        number,
    )


def clear():
    for f in (
        row,
        tree,
        one,
        basis,
        space,
        words,
        cyclic,
        trace_relations,
        reverse,
        flip,
        project,
        divide,
    ):
        f.cache_clear()


def main():
    lower_counts()
    total = [0] * 19
    for sign in (-1, 1):
        for i, mult in enumerate((1, 1, 1, 6)):
            result = one_sector(sign, i)
            total = [n + mult * x for n, x in zip(total, result, strict=True)]
            clear()
    print("Both signs", total)
    assert total[:16] == [
        413,
        797,
        403,
        394,
        368,
        249,
        85,
        72,
        53,
        20,
        227,
        10,
        12,
        72,
        2,
        11,
    ]
    assert total[16:] == [99, 99, 21]
    assert total[5] - total[6] == 6 * 24 + 3 * 6 + 2
    assert (
        total[3] - (total[5] - total[6]) - total[7] - total[8]
        == total[6] + total[9]
        == 105
    )


if __name__ == "__main__":
    main()
