"""First incoming order ten. All first-jet identities and lower corrections."""

from collections import Counter
from fractions import Fraction as F
from math import factorial as fac
import sympy as sy

from prefix import projections, raw
from eleventh import polarize
from seventh import coefficients, verify_minor
from planes import weights
from cartan_rank import report
import axial_planes as pl
import poles

# Axial paths. w,s,d,a,b are the linear mark, scalar cubic, mixed cubic,
# and two odd quadratic paths. v and q are the scalar and mixed quintics.
PATHS = {**pl.dev, "v": (5, ""), "q": (5, "LM")}
EIGHT = ("", "w", "ww", "s", "www", "ab", "ws", "d")
NINE = EIGHT + (
    "wwww",
    "wab",
    "wws",
    "ss",
    "wd",
    "v",
    "wwwww",
    "wwab",
    "wwws",
    "wss",
    "wwd",
    "sd",
    "wv",
    "q",
)
AXIAL = [(7, ""), (7, "w")] + [(8, i) for i in EIGHT] + [(9, i) for i in NINE]
# Closed spectators z=S, g=ordinary quadratic, o=two single traces.
EXTRA = [("zz", 2, 2), ("zzz", 3, 3), ("zww", 3, 3), ("zg", 3, 1), ("o", 3, 1)]
ROWS = AXIAL + [(j, t) for t, e, b in EXTRA for j in (8, 9)] + [(8, "zw")]


def filtered_dimensions():
    for d in (3, 4):
        for j, e in ((7, [1, 1]), (8, [1, 1, 3, 8]), (9, [1, 1, 3, 8, 20, 51])):
            b = report(30 + d, 15 + d, j)
            assert [v["upper"] for v in b["defects"]] == e
            assert sum(v["poles"] for v in b["defects"]) == int(j == 9)
    levels = []
    for e in range(6):
        ranks = []
        for t in poles.types(e, 6):
            b = sum(g for n, g in t) // 2
            assert b <= e and (2 * (5 - e) + 6 - b) * (7 - b) > 0
            v = polarize(8, t)
            assert v == sum(
                n for shape, n in poles.singlet(t).items() if not shape or shape[0] <= 8
            )
            ranks.append(v)
        levels.append(ranks)
    assert [sum(a) for a in levels] == [1, 1, 3, 8, 20, 47]
    print("Identity bound", 2 + 13 + 84, "first grade-eight ranks", levels)


def axis(d, j, paths):
    """One grade-eight leading value in distinct-plane coordinates."""
    if j == 7:
        return {}
    assert j in (8, 9)
    p = 15 + d
    m = p - 3 - j - sum(len(PATHS[x][1]) for x in paths) // 2
    defect = sum(2 * PATHS[x][0] + len(PATHS[x][1]) - 2 for x in paths) // 2
    assert m >= 0 and defect <= 2 * j - 13
    z = Counter(paths)

    def take(v):
        return {k: c for k, c in v.items() if all(k.count(i) <= z[i] for i in z)}

    f = []
    slopes = []
    for marker in z:
        n, labels = PATHS[marker]
        f.append(pl.mul(pl.mono(marker), pl.powr(pl.A, n), pl.mono(labels)))
        slopes.append(
            pl.mul(
                pl.mono(marker),
                pl.plus(
                    *(
                        pl.mul(pl.powr(pl.A, i), pl.powr(pl.B, n - 1 - i))
                        for i in range(n)
                    )
                ),
                pl.mono(labels),
            )
        )
    change = pl.plus(*f)
    log = take(
        pl.planes(pl.mul(change, pl.plus(pl.scale(pl.A, -2), pl.scale(change, -1))), 1)
    )
    exp = term = pl.mono("")
    for i in range(1, len(paths) + 1):
        term = take(pl.scale(pl.mul(term, log), F(1, i)))
        exp = pl.plus(exp, term)
    val = pl.mul(exp, pl.plus(pl.mono(""), pl.mono("ef", 2)))
    if j == 9:
        root = pl.mul(
            pl.plus(pl.mono("L"), pl.mono("l", -1)),
            pl.plus(pl.mono("M"), pl.mono("m", -1)),
            pl.plus(pl.mono(""), pl.mono("tLM", 2)),
            pl.plus(pl.mono(""), *slopes),
        )
        val = pl.mul(val, pl.planes(pl.scale(root, -4), 2))
    result = Counter()
    for key, v in val.items():
        rest, sg = pl.take(key, paths + "ef")
        if not sg or any(y in z for y in rest):
            continue
        mixed = m - rest.count("t")
        if mixed < 0:
            continue
        labels = tuple(y for y in rest if y.startswith("Y"))
        k = sum(int(y[1]) for y in labels) // 2 + rest.count("+")
        if k > 4:
            continue
        used = p + 4 - sum((int(y[1]) + len(y) - 2) // 2 - 1 for y in labels)
        w = F(v * sg * 4**mixed * (-1) ** k * fac(4), 2 * fac(mixed) * fac(4 - k))
        if "_" in rest:
            assert "t" not in rest and rest.count("_") == 1
            w *= F(30 + d, 2) - used
        result[labels] += w
    norm = F(fac(paths.count("w")) * fac(paths.count("s")) * fac(m), 2 ** (m + d))
    return {k: norm * v for k, v in result.items() if v}


def leading(d):
    cols = [axis(d, j, t) for j, t in AXIAL]
    keys = sorted(set().union(*cols))
    assert len(keys) == 18
    return sy.Matrix([[c.get(k, 0) for c in cols] for k in keys]).row_join(
        sy.zeros(18, 5)
    )


def spectators(d):
    H = sy.zeros(11, 5)
    for i, (name, e, b) in enumerate(EXTRA):
        H[2 * i, i] = -(d + 13 - 2 * e - b)
        H[2 * i + 1, i] = 1
        if name == "zww":
            H[-1, i] = 2
    return sy.diag(sy.eye(len(AXIAL)), H)


# At grade six the equivalent permutations of three identical K2 tensors
# occur more than once. Use the three indicated pairing graphs.
OUTPUT = {
    6: [((), 0), (("K2",), 0), (("K2", "K2"), 0), (("K2", "K2"), 1)]
    + [(("K2", "K2", "K2"), i) for i in (0, 1, 3)]
    + [(("K2", "T4"), i) for i in (0, 1)]
    + [(("K4",), 0)]
    + [(("L3", "M3"), i) for i in (0, 1)]
    + [(("T4",), 0)],
    4: [((), 0), (("K2",), 0), (("K2", "K2"), 0), (("T4",), 0)],
    2: [((), 0), (("K2",), 0)],
}


def matrix(d, data):
    blocks = [leading(d)]
    H = spectators(d)
    for s in (6, 4, 2):
        v = projections(d, s, ROWS, data)
        Z = sy.Matrix([[c.get(k, 0) for c in v] for k in OUTPUT[s]]) * H
        blocks.append(Z)
    R = sy.Matrix.vstack(*blocks)
    assert R.shape == (37, 37)
    return R


def formula(d):
    a = (
        d**9
        * (d - 2) ** 3
        * (d - 1) ** 2
        * (d + 1) ** 3
        * (d + 2) ** 14
        * (d + 3) ** 4
        * (d + 4) ** 3
        * (d + 5) ** 2
    )
    b = (
        (d + 7)
        * (d + 11)
        * (d + 14)
        * (d * d + 3 * d - 1) ** 2
        * (d * d + 7 * d + 9) ** 4
    )
    c = (
        2 * d**6
        + 74 * d**5
        + 1059 * d**4
        + 7342 * d**3
        + 25540 * d * d
        + 42150 * d
        + 26325
    )
    return F(
        a * b * c,
        566851023715243512396308576268298049901003019928784076800000000000000000000,
    )


def polynomial_test(data):
    # The entry degree is bounded by eight. Include three extra controls.
    values = [matrix(d, data) for d in range(3, 15)]
    assert [values[0][:n, :].to_DM().rank() for n in (18, 31, 35, 37)] == [
        18,
        31,
        35,
        37,
    ]
    diff = []
    while values:
        diff.append(values[0])
        values = [b - a for a, b in zip(values, values[1:])]
    assert all(v.is_zero_matrix for v in diff[9:])
    diff = diff[:9]
    degrees = [max(i for i, B in enumerate(diff) if any(B[j, :])) for j in range(37)]
    assert degrees[:18] == [1] * 18 and sum(degrees) == 111
    # Newton expansion of every entry, then 112 independent rational determinants.
    for d in range(3, 115):
        observed = sy.Rational(diff[0].to_DM().det())
        assert observed == formula(d) and observed > 0
        for j in range(8):
            diff[j] = diff[j] + diff[j + 1]
    print(
        "Positive minor", formula(3), "at d=3, determinant degree bound", sum(degrees)
    )
    print("Ranks at d=3", 18, 31, 35, 37)


def upper():
    verify_minor(13, 10, 27, -63922176)
    n, p, terms = coefficients(13, 3, 10)
    assert (n, p) == (33, 18) and any(j == 10 for j, t in terms)
    assert weights(n, p, 10, 0, 0) == (
        108,
        (10, 10, 10, 8, 8, 45),
        (0, 0, 0, 18, 18, 36),
    )
    assert weights(n, p, 10, 1, 10) == (
        192,
        (32, 20, 20, 8, 8, 67),
        (22, 10, 10, 18, 18, 58),
    )
    assert n + 2 - 2 * (p - 10) == 19
    print("SO", n + 2, *weights(n, p, 10, 1, 10), "coefficient", 2**8)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    filtered_dimensions()
    polynomial_test(raw())
    upper()
