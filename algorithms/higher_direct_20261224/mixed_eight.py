"""First incoming differential of the two marked grade-four targets. See MIXED_EIGHT.md."""

from fractions import Fraction as F
from math import factorial as fac

import sympy as sy

import prefix
from eleven_more import differences, requests, tests
from eleventh import polarize
from planes import pairing, times_det, weights
from seventh import matrix, positions
from tenth import PATHS
import axial_planes as pl
from cartan_rank import report
import poles

# Ordered as in the determinant. The last two pairs in AXES are summed
# over their two dotted orientations before computing any ranks.
TEN = (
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
ELEVEN = TEN + (
    "wwwww",
    "wwab",
    "wwws",
    "sab",
    "wss",
    "wwd",
    "sd",
    "wv",
    "q",
    "wwwwww",
    "wwwab",
    "wwwws",
    "wsab",
    "wwss",
    "wwwd",
    "dab",
    "wsd",
    "wwv",
    "dd",
    "wq",
    "ib",
    "wib",
    "aj",
    "waj",
)
FIRST = [(8, "")] + [(9, t) for t in ("", "w", "ww", "s", "zz")]
AXES = [(10, t) for t in TEN] + [(11, t) for t in ELEVEN]
ROWS = FIRST + AXES + [(10, "zz"), (11, "zz"), (4, "w")]
LIMITS = ((8, 3, 4), (6, 5, 3), (4, 7, 2))
PIVOTS = (
    *range(37),
    40,
    41,
    57,
    58,
    63,
    64,
    65,
    77,
    80,
    81,
    82,
    83,
    84,
    85,
    86,
    90,
    93,
    96,
    97,
    98,
    100,
)
VALUE = F(
    26402645604053738825,
    9423680491889587326096623821847942940182887988186475915927416645615616,
)


def dimensions():
    for d in (3, 4):
        n, p = 36 + d, 18 + d
        assert [report(n, p, j)["upper"] for j in range(8, 12)] == [1, 5, 33, 227]
        a = report(n, p, 11)["defects"][-1]
        assert (a["contracts"], a["poles"]) == (143, 1)
        b = report(n - 2, p, 10)
        assert b["lower"] == 222 and b["defects"][-1]["ordered_lower"] == 137
    dims = []
    for e in range(7):
        k = 0
        for t in poles.types(e, 7):
            b = sum(g for n, g in t) // 2
            assert b <= e and 2 * (6 - e) + 7 - b > 0
            q = sum(poles.singlet(t).values())
            if e <= 4:
                assert sum(n for n, g in t) <= 8 and polarize(8, t) == q
            k += q
        dims.append(k)
    assert dims == [1, 1, 3, 8, 20, 52, 143]
    assert 222 + 33 + 11 == 1 + 5 + 33 + sum(dims) - 1 == 266
    print("Contractions", dims, "bound", 266, "leading", 222, "after subtraction", 33)


def shifted_axes(d):
    pl.dev.update({**PATHS, "i": (4, "L"), "j": (4, "M")})
    pl.odd.update("ij")
    p = 18 + d
    values = []
    for j, t in AXES:
        b = sum(len(pl.dev[u][1]) for u in t) // 2
        m = p - 3 - j - b
        assert m >= 0 and sum(pl.dev[u][0] - 1 for u in t) + b <= 2 * j - 16
        norm = F(fac(t.count("w")) * fac(t.count("s")) * fac(m), 2 ** (m + d))
        values.append(pl.scale(pl.raw(t, j, p, 36 + d), norm))
    keys = sorted(set().union(*values))
    M = sy.Matrix([[a.get(k, 0) for a in values] for k in keys])
    # Sum (ib,aj) and (wib,waj) in the order plus,minus. The two
    # dotted-swapped antisymmetric keys now give opposite rows.
    P = M[:, :-4].row_join(M[:, -4:-2] + M[:, -2:])
    drop = []
    for i, key in enumerate(keys):
        if "Y3M" in key and "Y5L" in key:
            j = keys.index(
                tuple("Y3L" if x == "Y3M" else "Y5M" if x == "Y5L" else x for x in key)
            )
            assert P[i, :] == -P[j, :]
            drop.append(i)
    assert len(keys) == 33 and len(drop) == 2
    keep = [i for i in range(len(keys)) if i not in drop]
    return tuple(keys[i] for i in keep), sy.zeros(31, len(FIRST)).row_join(
        P[keep, :]
    ).row_join(sy.zeros(31, 2))


def all_tests(weight):
    """The whole ordinary matching list, without looking at any coefficients."""
    keys = []
    for e in range(weight + 1):
        for typ in poles.types(e, weight):
            singles = iter(["L", "M"])
            labels = tuple(
                sorted(
                    (next(singles) if g == 1 else "T" if not g else "K") + str(n)
                    for n, g in typ
                )
            )
            keys.extend((labels, i) for i in range(len(prefix.ax.pairings(labels))))
    return sorted(keys)


def system(data, d):
    keys, A = shifted_axes(d)
    labels = [keys]
    blocks = [A]
    H = sy.diag(
        sy.eye(len(FIRST) + len(AXES) - 4),
        sy.eye(2).col_join(sy.eye(2)),
        sy.Matrix([-(d + 10), 1]),
        sy.eye(1),
    )
    for s, h, e in LIMITS:
        k, z = tests(data, 36 + d, 18 + d, ROWS, s, h, e)
        assert (
            z[:, -7:-5] == z[:, -5:-3]
        )  # opposite dotted orientations at the tested weights
        assert k == all_tests(e)
        labels.append(k)
        blocks.append(z * H)
    assert [m.shape for m in blocks] == [(31, 58), (50, 58), (15, 58), (5, 58)]
    return labels, sy.Matrix.vstack(*blocks)


def controls(data, A):
    """Compare three separate residue cancellations with the native tests."""
    rows, cols = positions(16, 11)
    cols = [k for k in cols if k[0] >= 4]
    P = sy.Matrix.hstack(
        *[
            sum(
                (
                    A[:, ROWS.index((j, "w" * w + v))]
                    for v in (("ab", "d") if t else ("",))
                ),
                sy.zeros(A.rows, 1),
            )
            for j, w, t in rows
        ]
    )
    for s, n, r in ((10, 31, 9), (8, 81, 16), (6, 96, 21)):
        M = matrix(16, 3, rows, [k for k in cols if k[0] >= s])
        assert M.to_DM().rank() == r == M.col_join(P[:n, :]).to_DM().rank()
    M = matrix(16, 3, rows, cols)
    assert M.to_DM().rank() == 22
    v = sy.Matrix(next(iter(sy.linsolve((M, sy.eye(M.rows)[:, 0])))))
    keys, T = tests(data, 39, 21, [(4, u) for u in ("", "w", "ww")], 4, 0, 2)
    assert keys == all_tests(2)
    assert P * v == sy.zeros(96, 1).col_join(T[:, 0])
    assert T[:, 1] == A[96:, -1]
    assert T[:, 2] == sy.Matrix([0, 0, -F(1, 23040), -F(1, 23040), 0])
    dual = A[list(PIVOTS), :].inv()[-1, :]
    assert dual[:, -4:] * T[[0, 1, 2, 4], :] == sy.Matrix([[0, 1, -F(137471, 75310)]])
    print("Unmarked, one mark, two marks", 0, 1, -F(137471, 75310))
    return T[:, 2]


def earlier(data):
    samples = [system(data, d) for d in range(3, 14)]
    assert all(k == samples[0][0] for k, a in samples)
    a = [x for k, x in samples]
    assert a[0].T.rref()[1] == PIVOTS
    assert [a[0][:i, :].to_DM().rank() for i in (31, 81, 96, 101)] == [31, 46, 54, 58]
    assert a[0][:, :-1].to_DM().rank() == 57
    second = controls(data, a[0])
    diff = differences(a)
    for m in diff[2:]:
        assert m[:31, :].is_zero_matrix
    for m in diff[8:]:
        assert m[:81, :].is_zero_matrix
    assert diff[9][:96, :].is_zero_matrix and diff[10].is_zero_matrix
    deg = [max(i for i, m in enumerate(diff) if any(m[j, :])) for j in range(101)]
    h = sum(deg[j] for j in PIVOTS)
    g = sum(sorted(deg[:81], reverse=True)[:47])
    assert (h, g) == (187, 251)
    seq = []
    two = []
    for k in range(g + 1):
        B = diff[0]
        assert B[:81, :].to_DM().rank() == 46
        if k <= h:
            minor = B[list(PIVOTS), :]
            seq.append(sy.Rational(minor.to_DM().det()))
            # At weight <=2 both J insertions must be bilinear, hence
            # the last column for two marks is constant in d.
            minor[-4:, -1] = second[[0, 1, 2, 4], :]
            two.append(sy.Rational(minor.to_DM().det()))
        for i in range(9):
            diff[i] = diff[i] + diff[i + 1]
    ds = differences(seq)
    assert (
        ds[0] == VALUE and min(ds) >= 0 and max(i for i, v in enumerate(ds) if v) == 91
    )
    dt = differences(two)
    assert (
        dt[0] == -F(137471, 75310) * VALUE
        and max(dt) == 0
        and max(i for i, v in enumerate(dt) if v) == 90
    )
    print(
        "Two-mark determinant at d=3",
        dt[0],
        "degree",
        90,
        "all forward differences nonpositive",
    )
    print("Singlet ranks at d=3", 31, 46, 54, "57 -> 58")
    print(
        "Determinant at d=3", ds[0], "degree", 91, "all forward differences nonnegative"
    )
    print(
        "Earlier bound saturated",
        222 + 33 + 57 - 46,
        "including target",
        222 + 33 + 58 - 46,
    )


def upper():
    rows, cols = positions(16, 12)
    cols = [k for k in cols if k[0] >= 4]
    degree = sum(j - w - 2 * t for j, w, t in rows) - sum(
        s - i - 2 * h for s, i, h in cols
    )
    assert degree == 46 and len(rows) == len(cols) == 35 and cols[1] == (4, 1, 0)
    seq = [
        sy.Rational(matrix(16, d, rows, cols).to_DM().det())
        for d in range(3, 6 + degree)
    ]
    assert seq[:3] == [
        -2785501930617752371200,
        -3278558145649762212249600,
        1364926057346579999394816000,
    ]
    ds = differences(seq[2:])
    assert min(ds) >= 0 and max(i for i, v in enumerate(ds) if v) == 40
    M = matrix(16, 3, rows, cols)
    source = M.inv()[:, 1]
    assert M * source == sy.eye(35)[:, 1]
    top = {row: z for row, z in zip(rows, source) if row[0] == 12 and z}
    assert top == {
        (12, 6, 0): F(5656802115, 185720162),
        (12, 4, 1): F(1885600705, 557160486),
        (12, 5, 1): F(507218609, 557160486),
    }
    assert F(fac(13), 2**13 * pairing(4, 0)) == F(3003, 4096)
    assert F(2 * fac(12), 2**12 * pairing(4, 0)) == F(231, 1024)
    other = M.inv()[:, 2]
    assert M * other == sy.eye(35)[:, 2]
    assert any(v for row, v in zip(rows, other) if row[0] == 12)
    print("Upper determinants", *seq[:3], "source", top)


def transfer():
    # Independent monomial evaluation of both free-plane terms on the
    # retained flavour singlet det(X)^4.
    def extract(powers):
        f = {tuple(powers) + (0,) * 6: 1}
        for _ in range(4):
            f = times_det(f, False)
        for _ in range(4):
            f = times_det(f, True)
        return f.get((0, 1, 1) + (0,) * 6, 0)

    assert extract([2, 0, 0]) == 0 and extract([0, 1, 1]) == pairing(4, 1)
    for k, q in [(0, 0), (1, 8)]:
        level, source, _ = weights(39, 21, 12, k, q)
        target = tuple(x + y for x, y in zip(source, (-8, -8, -8, 8, 8, -7)))
        assert 2 * sum(target[:3]) + 3 * sum(target[3:5]) == level
        print(
            "SO",
            39 + 2 * k,
            "level",
            level,
            source,
            "->",
            target,
            "image",
            2**q if k else -1,
        )
    assert 41 - 2 * (21 - 12) == 23


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    dimensions()
    upper()
    transfer()
    earlier(prefix.raw(requests(LIMITS)))
