"""The first eleventh map for N-p-2=14. See ELEVEN_MORE.md."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import factorial as fac
import sympy as sy

import prefix
from prefix import ax
from tenth import PATHS
from eleventh import polarize
from planes import weights
from seventh import matrix
from cartan_rank import report
import axial_planes as pl
import poles

# Each is a divided coefficient. For dd the second mixed cubic retains 1/2!.
BEFORE = (
    [(7, "")]
    + [(8, t) for t in ("", "w", "ww", "s")]
    + [
        (9, t)
        for t in (
            "",
            "w",
            "ww",
            "s",
            "www",
            "ab",
            "ws",
            "d",
            "wwww",
            "wab",
            "wws",
            "ss",
            "wd",
            "v",
        )
    ]
)
TOP = (
    {"wwwwww": 1},
    {"wwwww": 48, "wwwab": 4, "wwwws": 1},
    {"wwwww": 9, "wwwab": 1, "wwwd": 1},
    {
        "wwab": -F(16, 3),
        "wwws": 4,
        "wwd": -F(52, 3),
        "wwss": F(1, 6),
        "wsd": -F(2, 3),
        "wwv": -F(1, 6),
        "dd": F(2, 3),
        "wq": 1,
    },
)
AXES = sorted(set().union(*TOP))
CHANGE = sy.Matrix([[v.get(t, 0) for v in TOP] for t in AXES])
ROWS = BEFORE + [(10, t) for t in AXES] + [(8, "zz"), (9, "zz")]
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
    32,
    33,
    34,
    46,
    49,
    50,
    51,
    52,
    53,
    54,
    55,
    59,
    62,
    65,
    66,
)
LIMITS = ((8, 2, 4), (6, 4, 3), (4, 6, 1))


def dimensions():
    for d in (3, 4):
        r = report(32 + d, 16 + d, 10)
        assert (r["upper"], r["lower"]) == (226, 222)
        e = r["defects"][-1]
        assert (e["contracts"], e["poles"], e["ordered_lower"]) == (143, 2, 137)
        for j, u in [(7, 1), (8, 5), (9, 33)]:
            assert report(32 + d, 16 + d, j)["upper"] == u
    m = sy.Symbol("m")
    minor = sy.Matrix([[2 * m, -8 * m - 32], [-6 * m, 16 * m + 88]])
    assert sy.expand(minor.det() + 16 * m * (m + 1)) == 0
    dims = []
    for e in range(5):
        a = 0
        for typ in poles.types(e, 7):
            b = sum(g for n, g in typ) // 2
            assert b <= e and (2 * (4 - e) + 7 - b) * (8 - b) > 0
            k = polarize(8, typ)
            assert k == sum(poles.singlet(typ).values())
            a += k
        dims.append(a)
    assert dims == [1, 1, 3, 8, 20]
    print("Grade ten", 226, 222, "earlier", 1, 5, 33, "angular ranks", dims)


def top():
    pl.dev.update(PATHS)
    for d in (3, 4):
        cols = []
        for t in AXES:
            b = sum(len(PATHS[x][1]) for x in t) // 2
            m = d + 3 - b
            norm = F(fac(t.count("w")) * fac(t.count("s")) * fac(m), 2 ** (m + d))
            cols.append(pl.scale(pl.raw(t, 10, 16 + d), norm))
        keys = sorted(set().union(*cols))
        P = sy.Matrix([[a.get(k, 0) for a in cols] for k in keys])
        assert (P * CHANGE).is_zero_matrix
    print("All four grade-ten symbols vanish")


def requests(limits=LIMITS):
    """Split log plus possible ordinary or single-gaugino derivatives."""
    plan = {}
    for s, h, e in limits:
        for length in range(0, min(h + 1, e + 1) + 1):
            for sizes in combinations_with_replacement(range(2, 7), length):
                odd = sum(n % 2 for n in sizes)
                twice = sum(2 * n - 2 - n % 2 for n in sizes)
                if odd > 2 or twice > 2 * e + 2 * int(not odd):
                    continue
                shifts = 0 if twice > 2 * e else 2 - odd
                for lab in product(*map(prefix.triples, sizes)):
                    if any(
                        x > y and a == b
                        for x, y, a, b in zip(lab, lab[1:], sizes, sizes[1:])
                    ):
                        continue
                    degree = [sum(int(x[i]) for x in lab) for i in range(3)]
                    bal = abs(degree[1] - degree[2])
                    if max(degree) > s or bal > shifts or (bal and twice > 2 * e - 2):
                        continue
                    rev = h if not bal and not odd and twice <= 2 * e else -1
                    key = "".join(lab) or "-"
                    old = plan.get(key, (0, -1, 0))
                    plan[key] = tuple(map(max, old, (h, rev, shifts)))
    return [
        f"{h} {rev} {shifts} {key}" for key, (h, rev, shifts) in sorted(plan.items())
    ]


def tests(data, n, p, rows, s, h, e):
    """All pairings of centered moments of weight at most e."""
    row = prefix.derive(prefix.logdata(data, n, h, 2 * e), h, 2 * e)

    def project(j, t):
        out = Counter()
        if j < s:
            return out
        for (i, m), x in row(j, t, p).items():
            if i != j - s:
                continue
            # Group the symmetric tensors by species, including K2 versus K4.
            mon = tuple(sorted(m, key=lambda a: (ax.tag(a), a)))
            names, coeff = ax.project(s, mon)
            for q, a in enumerate(coeff):
                out[names, q] += a * x * (-2) ** i
        return {k: v for k, v in out.items() if v}

    values = [project(*a) for a in rows]
    keys = sorted(set().union(*values))
    return keys, sy.Matrix([[v.get(k, 0) for v in values] for k in keys])


def system(data, d):
    H = sy.diag(sy.eye(19), CHANGE, sy.Matrix([-(d + 6), 1]))
    blocks = []
    for s, h, e in LIMITS:
        k, z = tests(data, 32 + d, 16 + d, ROWS, s, h, e)
        blocks.append(z * H)
    assert [m.rows for m in blocks] == [50, 15, 2]
    assert not any(blocks[0][:, -1])
    return sy.Matrix.vstack(*blocks)


def differences(seq):
    out = []
    while seq:
        out.append(seq[0])
        seq = [y - x for x, y in zip(seq, seq[1:])]
    return out


def factor(d):
    return (
        d**2
        * (d + 2) ** 6
        * (d + 3)
        * (d + 4) ** 4
        * (d + 5)
        * (d + 6)
        * (d + 7)
        * (d + 9) ** 2
        * (d * d + 7 * d + 9) ** 2
        * (d * d + 11 * d + 27)
        * (d**4 + 26 * d**3 + 236 * d * d + 871 * d + 1125)
    )


def earlier(data):
    a = [system(data, d) for d in range(3, 13)]
    assert a[0].T.rref()[1] == PIVOTS
    assert [a[0][:i, :].to_DM().rank() for i in (50, 65, 67)] == [14, 22, 24]
    diff = differences(a)
    # Entry degrees bounded by 6,7,7, with additional controls.
    assert all(m.is_zero_matrix for m in diff[8:])
    diff = diff[:8]
    degree = [max(i for i, v in enumerate(diff) if any(v[j, :])) for j in range(67)]
    assert max(degree[:50]) == 5 and sum(degree[i] for i in PIVOTS) == 87
    base = None
    for d in range(3, 91):
        X = diff[0]
        assert X[:50, :].to_DM().rank() == 14
        det = sy.Rational(X[list(PIVOTS), :].to_DM().det())
        if d == 3:
            assert det < 0
            base = det / factor(3)
        assert det == base * factor(d)
        for i in range(7):
            diff[i] = diff[i] + diff[i + 1]
    print("Positive determinant divided by its factors", base)
    print("Ranks at d=3", 14, 22, 24, "full lower rank", 33 + 24 - 14)


def upper():
    rows = [
        (j, w, 0)
        for j in range(7, 12)
        for w in range(1 + min(2 * j - 14, 16 - j))
        if (j, w) != (11, 0)
    ]
    cols = [(s, i, 0) for s in range(0, 12, 2) for i in range(s // 2 + 1)]
    degree = sum(j - w for j, w, _ in rows) - sum(s - i for s, i, _ in cols)
    assert len(rows) == len(cols) == 21 and degree == 47
    seq = [sy.Rational(matrix(14, d, rows, cols).to_DM().det()) for d in range(3, 52)]
    assert seq[:2] == [-175905838080, 1217840357048320]
    assert min(differences(seq[1:])) >= 0
    M = matrix(14, 3, rows, cols)
    source = M.inv()[:, 0]
    assert any(v for (j, w, t), v in zip(rows, source) if j == 11)
    assert M * source == sy.eye(21)[:, 0]
    assert weights(35, 19, 11, 0, 0) == (
        114,
        (11, 11, 11, 8, 8, 48),
        (0, 0, 0, 19, 19, 38),
    )
    assert weights(35, 19, 11, 1, 11) == (
        206,
        (35, 22, 22, 8, 8, 72),
        (24, 11, 11, 19, 19, 62),
    )
    assert 37 - 2 * (19 - 11) == 21
    print(
        "Upper determinants",
        *seq[:2],
        "SO(37)",
        *weights(35, 19, 11, 1, 11),
        "image",
        2**9,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    dimensions()
    top()
    earlier(prefix.raw(requests()))
    upper()
