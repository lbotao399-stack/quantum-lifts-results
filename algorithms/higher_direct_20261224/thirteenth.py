"""The first thirteenth differential. See THIRTEENTH.md."""

from fractions import Fraction as F
from math import factorial as fac

import sympy as sy

import prefix
from mixed_eight import ELEVEN, TEN, all_tests
from eleventh import polarize
from eleven_more import differences, requests, tests
from planes import weights
from seventh import matrix, positions
from tenth import PATHS
import axial_planes as pl
from cartan_rank import lr
import poles


TOP = [
    {"wwwwwww": 1},
    {"wwwwww": 57, "wwwwab": 5, "wwwwws": 1},
    {"wwwwww": 9, "wwwwab": 1, "wwwwd": 1},
    {
        "wwwab": -F(32, 9),
        "wwwws": F(8, 3),
        "wwwd": -F(128, 9),
        "wwwss": F(1, 9),
        "wwsd": -F(2, 3),
        "wwwv": -F(1, 9),
        "wdd": F(4, 3),
        "wwq": 1,
    },
    {
        "wwwab": F(68, 3),
        "wwwws": -17,
        "wwwd": F(272, 3),
        "wwsab": -1,
        "wwwss": -F(1, 3),
        "wdab": 2,
        "wwib": 1,
        "wwsd": 1,
        "wwwv": F(1, 3),
        "wwaj": 1,
    },
]
AXES = sorted(set().union(*TOP))
TOP_CHANGE = sy.Matrix([[v.get(t, 0) for v in TOP] for t in AXES])
OTHER = (
    [(9, ""), (9, "w")]
    + [(10, t) for t in TEN[:8]]
    + [(11, t) for t in (*ELEVEN[:23], "ib", "aj")]
)
EXTRA = [("zz", 2, 2), ("zzz", 3, 3), ("o", 3, 1), ("zg", 3, 1), ("zww", 3, 3)]
ROWS = (
    OTHER
    + [(12, t) for t in AXES]
    + [(j, t) for t, e, b in EXTRA for j in (10, 11)]
    + [(10, "zw")]
)
LIMITS = ((10, 2, 5), (8, 4, 4), (6, 6, 2))
PIVOTS = (
    0,
    1,
    2,
    4,
    5,
    9,
    10,
    26,
    27,
    99,
    100,
    101,
    102,
    122,
    123,
    124,
    125,
    128,
    169,
    178,
    181,
    184,
    187,
    196,
    205,
    206,
    207,
    208,
    209,
    210,
    212,
    214,
    215,
    217,
    220,
    231,
    232,
    233,
    237,
    239,
    251,
    255,
    256,
    257,
)


def dimensions():
    upper = []
    leading = []
    for e in range(8):
        contractions = 0
        sizes = set()
        for t in poles.types(e, 7):
            q = sum(poles.singlet(t).values())
            b = sum(g for n, g in t) // 2
            assert b <= e
            if e <= 5:
                assert polarize(10, t) == q
                assert 2 * (5 - e) + 8 - b > 0
            contractions += q
            sizes.add((tuple(sorted(n + g for n, g in t)), b))
        upper.append(contractions)
        pair = [sum(lr(n, 12, m, b) for n, b in sizes) for m in (7, 8)]
        assert pair[0] == pair[1]
        leading.append(pair[0])
    assert upper == [1, 1, 3, 8, 20, 52, 143, 389]
    assert leading == upper[:-1] + [382]
    # Strip the common pole, encoding f*h by x and eta*xi/(t*h^2) by y.
    m, x, y = sy.symbols("m x y")
    cols = []
    for k, power in [(3, 1), (2, 3)]:
        a = (
            (
                (-1 + x) ** k
                * (-2 + (12 - 6 * x) * y) ** power
                * (1 - 2 * (m - power) * y)
            )
            .expand()
            .coeff(y, 1)
        )
        cols.append([a.coeff(x, i) for i in range(2)])
    assert sy.Matrix(cols).det().expand() == -64 * (m * m + 5 * m + 12)
    assert sum(upper) - 2 == 615 and sum(leading) == 610
    assert sum(upper[:6]) == 85 and sum(upper[:4]) == 13 and sum(upper[:2]) == 2
    print("Grade twelve", upper, "minus two poles. Ordered", leading)
    print("Earlier grades", 2, 13, 85, "total bound", 715)


def top():
    pl.dev.update({**PATHS, "i": (4, "L"), "j": (4, "M")})
    pl.odd.update("ij")
    for d in (3, 4):
        p = d + 19
        v = []
        for t in AXES:
            b = sum(len(pl.dev[u][1]) for u in t) // 2
            m = p - 15 - b
            assert m >= 0 and sum(pl.dev[u][0] - 1 for u in t) + b <= 7
            f = F(fac(t.count("w")) * fac(t.count("s")) * fac(m), 2 ** (m + d))
            v.append(pl.scale(pl.raw(t, 12, p, d + 38), f))
        keys = sorted(set().union(*v))
        A = sy.Matrix([[b.get(k, 0) for b in v] for k in keys])
        assert A.shape == (13, 17) and A.to_DM().rank() == 12
        assert (A * TOP_CHANGE).is_zero_matrix
    assert TOP_CHANGE.to_DM().rank() == 5
    print("Five whole grade-twelve symbols vanish")


def system(data, d):
    # Contract the two unlike dotted paths. The last input includes
    # +2(zw)_10 from the first variation of the two linear marks.
    H = sy.diag(
        sy.eye(len(OTHER) - 2),
        sy.ones(2, 1),
        TOP_CHANGE,
        *(sy.Matrix([-(d + 15 - 2 * e - b), 1]) for t, e, b in EXTRA),
    )
    H = H.col_join(sy.zeros(1, H.cols))
    H[-1, -1] = 2
    assert H.shape == (63, 44)
    blocks = []
    for s, h, e in LIMITS:
        keys, A = tests(data, d + 38, d + 19, ROWS, s, h, e)
        all_keys = all_tests(e)
        if s == 10:
            all_keys = sorted(all_keys + [(("L5", "M3"), i) for i in range(2)])
        assert keys == all_keys
        blocks.append(A * H)
    assert [A.rows for A in blocks] == [205, 50, 5]
    assert blocks[0][:, -5:].is_zero_matrix
    return sy.Matrix.vstack(*blocks)


def lower_factor(d):
    return (
        d**2
        * (d + 2) ** 6
        * (d + 4) ** 12
        * (d + 5)
        * (d + 6)
        * (d + 7) ** 3
        * (d + 9) ** 5
        * (d + 10) ** 2
        * (d + 11)
        * (d + 12) ** 2
        * (d**2 + 7 * d + 9) ** 3
        * (d**2 + 11 * d + 27) ** 6
        * (5 * d**2 + 115 * d + 632)
        * (d**4 + 26 * d**3 + 236 * d**2 + 871 * d + 1125)
        * (d**4 + 34 * d**3 + 416 * d**2 + 2159 * d + 4035)
        * (
            6 * d**6
            + 265 * d**5
            + 4667 * d**4
            + 42152 * d**3
            + 207049 * d**2
            + 526899 * d
            + 544842
        )
    )


def lower(data):
    samples = [system(data, d) for d in range(3, 14)]
    A = samples[0]
    assert A.T.rref()[1] == PIVOTS
    assert [A[:n, :].to_DM().rank() for n in (205, 255, 260)] == [24, 41, 44]
    diff = differences(samples)
    # Entrywise degree bounds 7,8,8, plus two checks beyond them.
    assert all(m.is_zero_matrix for m in diff[8:])
    deg = [max(i for i, m in enumerate(diff) if any(m[j, :])) for j in range(260)]
    h = sum(deg[i] for i in PIVOTS)
    g = sum(sorted(deg[:205], reverse=True)[:25])
    assert h == 189 and g == 150
    base = None
    for j in range(h + 1):
        B = diff[0]
        if j <= g:
            assert B[:205, :].to_DM().rank() == 24
        det = sy.Rational(B[list(PIVOTS), :].to_DM().det())
        if j == 0:
            assert det.p == 1036627358626059759627679
            base = det / lower_factor(3)
        assert det == base * lower_factor(3 + j)
        for i in range(7):
            diff[i] = diff[i] + diff[i + 1]
    print("Lower determinant divided by its positive factors", base)
    print("Earlier ranks at d=3", 24, 41, 44, "full rank", 610 + 85 + 44 - 24)


def upper():
    rows, cols = positions(17, 13)
    rows = [r for r in rows if r[0] != 13 or r[2] == 0 or r[1] <= 1]
    h = sum(j - w - 2 * t for j, w, t in rows) - sum(s - i - 2 * a for s, i, a in cols)
    assert len(rows) == len(cols) == 38 and h == 95 and cols[0] == (0, 0, 0)
    # First reconstruct the entries, each of degree at most 13. Then
    # interpolate the determinant through its proved degree bound.
    a = [matrix(17, d, rows, cols) for d in range(3, 18)]
    M = a[0]
    src = M.inv()[:, 0]
    assert M * src == sy.eye(38)[:, 0] and any(
        x for x, r in zip(src, rows) if r[0] == 13
    )
    diff = differences(a)
    assert diff[14].is_zero_matrix
    seq = []
    for k in range(h + 1):
        seq.append(sy.Rational(diff[0].to_DM().det()))
        for i in range(13):
            diff[i] = diff[i] + diff[i + 1]
    assert seq[:3] == [
        -3859495403928107876352000,
        -342410855485103649474883249766400,
        252866790065471269188324484536336384000,
    ]
    ds = differences(seq)
    assert max(i for i, v in enumerate(ds) if v) == 85
    sign_changes = []
    for d in range(3, 158):
        assert ds[0] != 0
        if ds[0] * (ds[0] + ds[1]) < 0:
            sign_changes.append(d + 1)
        for i in range(h):
            ds[i] += ds[i + 1]
    assert sign_changes == [5, 7, 158]
    assert ds[0] > 0 and min(ds) >= 0
    print("Upper determinant", *seq[:3], "degree 85, nonnegative differences at 158")
    assert weights(41, 22, 13, 0, 0) == (
        132,
        (13, 13, 13, 9, 9, 56),
        (0, 0, 0, 22, 22, 44),
    )
    assert weights(41, 22, 13, 1, 13) == (
        240,
        (41, 26, 26, 9, 9, 84),
        (28, 13, 13, 22, 22, 72),
    )
    assert 43 - 2 * (22 - 13) == 25
    print("SO(43)", *weights(41, 22, 13, 1, 13), "image", 2**11)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    dimensions()
    top()
    upper()
    lower(prefix.raw(requests(LIMITS)))
