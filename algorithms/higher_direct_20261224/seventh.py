"""Seventh incoming differential and the two longer upper bounds."""

from fractions import Fraction as F
from math import factorial as fac
from itertools import product

import sympy as sy

from cutseries import logs, pairs
from planes import convolution, weights, pairing
from series import evaluate

# (powers of x,b,C), with C of axial degree at least six.
CUBIC = {
    (0, 0, 1): 1,
    (0, 2, 0): -9,
    (2, 0, 0): -4,
    (2, 1, 0): 14,
    (4, 0, 0): -F(10, 3),
    (1, 1, 0): 14,
    (3, 0, 0): -F(25, 3),
}
UNIT = {(0, 0, 0): 1}
# c, top grade, minor size, determinant at d=3.
CASES = (
    (8, 6, 11, 240),
    (10, 7, 11, 194432),
    (13, 10, 27, -63922176),
    (15, 11, 27, 642292205486080),
)


def positions(c, r):
    rows = []
    for j in range((c + 1) // 2, r + 1):
        for t in (0, 1):
            for w in range(1 + min(2 * j - c - 3 * t, j - 3 * t, c + 2 - j - t)):
                if c == 15 and (j, w, t) == (11, 4, 1):
                    continue
                rows.append((j, w, t))
    cols = [
        (s, i, extra)
        for s in range(0, r + 1, 2)
        for i in range(1 + s // 2)
        for extra in (0, 1)
        if 2 * i + 6 * extra <= s
    ]
    return rows, cols


def entries(c, d, row, cols):
    j, w, t = row
    delta = 2 * j - c - w - 3 * t
    m = c + d - 1 - j - w - t
    assert min(m, delta) >= 0
    poly = convolution(delta, m, w)
    return [
        sum(
            (
                v * poly.get((j - s - k, i - b), 0)
                for (k, b, z), v in (CUBIC if t else UNIT).items()
                if z == extra
            ),
            F(),
        )
        for s, i, extra in cols
    ]


def matrix(c, d, rows, cols):
    return sy.Matrix([entries(c, d, row, cols) for row in rows]).T


def determinant(c, d, rows, cols):
    value = sy.Rational(matrix(c, d, rows, cols).to_DM().det())
    if c == 8:
        assert value == F(d * d * (d - 2) * (d + 1) * (d + 2) ** 2 * (d + 9), 45)
    if c == 10:
        assert value == F(
            d**4
            * (d - 2) ** 2
            * (d - 1)
            * (d + 1) ** 2
            * (d + 2) ** 3
            * (d + 3)
            * (d + 4) ** 2
            * (d + 11)
            * (d * d + 7 * d + 1),
            212625,
        )
    return value


def verify_minor(c, r, size, det):
    rows, cols = positions(c, r)
    assert len(rows) == len(cols) == size and cols[0] == (0, 0, 0)

    def weight(j, w, t):
        return j - w - 2 * t

    degree = sum(weight(*z) for z in rows) - sum(weight(*z) for z in cols)
    assert degree == {8: 9, 10: 20, 13: 36, 15: 63}[c]
    start = 5 if c == 13 else 3
    values = [determinant(c, d, rows, cols) for d in range(3, start + degree + 1)]
    assert values[0] == det
    if c == 13:
        assert values[:3] == [-63922176, -303613083648, 131051647254528]
    current = values[start - 3 :]
    forward = []
    while current:
        forward.append(current[0])
        current = [b - a for a, b in zip(current, current[1:])]
    assert forward[0] > 0 and min(forward) >= 0
    actual = max(i for i, n in enumerate(forward) if n)
    print(
        "c",
        c,
        "order bound",
        r,
        "size",
        size,
        "det(3)",
        det,
        "degree",
        actual,
        "positive from",
        start,
    )


def coefficients(c, d, r, verbose=False):
    rows, cols = positions(c, r)
    mat = matrix(c, d, rows, cols)
    e = sy.eye(len(cols))[:, 0]
    a = mat.inv() * e
    assert mat * a == e and any(v and j == r for (j, w, t), v in zip(rows, a))
    if verbose:
        print(c, d, "row weights", *a)
    p = c + 2 + d
    n = p + c + 2
    expand = {}
    for (j, w, t), z in zip(rows, a):
        if not z:
            continue
        m = p - j - 3 - w - t
        assert 3 * j + 6 + m - 2 * t == n + 1 + (2 * j - c - w - 3 * t)
        for name in ("ab", "d") if t else ("",):
            expand[j, "w" * w + name] = F(z) * F(fac(w) * fac(m), 2**m)
    return n, p, expand


def compare_coefficients():
    # Independent power expansion in the two paired variables.
    x, b, C = sy.symbols("x b C")
    T = (
        C
        - 9 * b * b
        - 4 * x * x
        + 14 * x * x * b
        - sy.Rational(10, 3) * x**4
        + 14 * x * b
        - sy.Rational(25, 3) * x**3
    )
    for c, r in ((8, 6), (10, 7), (13, 10), (15, 11)):
        rows, cols = positions(c, r)
        for d in (3, 4):
            for j, w, t in rows:
                f = sy.Poly(
                    (1 + 2 * x) ** (2 * j - c - w - 3 * t)
                    * (1 + x) ** (c + d - 1 - j - w - t)
                    * (b - x - sy.Rational(2, 3) * x * x) ** w
                    * T**t,
                    x,
                    b,
                    C,
                )
                observed = {
                    (j - k, i, extra): v
                    for (k, i, extra), v in f.terms()
                    if (j - k) % 2 == 0 and j - k >= 2 * i + 6 * extra
                }
                expected = {
                    col: v for col, v in zip(cols, entries(c, d, (j, w, t), cols)) if v
                }
                assert observed == expected
    print("column cutoff and independent symbolic expansion passed")


def check_pairs():
    # Remove marked letters in the literal two by two matrices.
    tested = 0
    for n in range(2, 9):
        for w in product("012", repeat=n):
            w = "".join(w)
            if w.count("1") != w.count("2"):
                continue

            def trace(skip):
                ans = 0
                for i in (0, 1):
                    val, j = 1, i
                    for p, t in enumerate(w):
                        if p in skip:
                            continue
                        if t == "0":
                            val *= (-1) ** j
                        elif int(t) == j + 1:
                            j ^= 1
                        else:
                            val = 0
                    if j == i:
                        ans += val
                return ans

            pi = [i for i in range(n) if w[i] == w[(i + 1) % n] == "0"]
            single, double = pairs(w)
            if w.count("1"):
                assert single * trace(()) == sum(trace({i}) for i in pi)
            else:
                assert single * (1 - (-1) ** n) == sum(trace({i}) for i in pi)
            assert double * trace(()) == sum(
                trace({i, j})
                for i, j in product(pi, repeat=2)
                if (j - i) % n not in {0, 1, n - 1}
            )
            tested += 1
    print("literal pair-collapse tests", tested)


def direct_words():
    # The expansion retains the common minus until the end.
    for review in (False, True):
        for s in (0, 2, 4):
            data = logs(s, review=review, fourth=True)
            for d in (3, 4, 7):
                n, p, rows = coefficients(8, d, 6)
                assert rows[6, "wab"] == rows[6, "wd"] != 0
                observed = evaluate(6, s, 0, n, p, rows, data)
                assert observed == ({} if s else {(): -F(1, 4)})
            print(
                "interleaved" if review else "sorted",
                "grade",
                s,
                "terms",
                sum(map(len, data.values())),
                flush=True,
            )


def seventh():
    from cartan_rank import report

    for d in (3, 4, 5):
        n, p, rows = coefficients(10, d, 7, True)
        lower = report(n, p, 6)
        assert lower["upper"] == lower["lower"] == 5
        assert [v["upper"] for v in lower["defects"]] == [1, 1, 3]
        assert convolution(0, p - 8, 0)[1, 0] == d + 4
        if d == 4:
            assert -F(1, 4) / rows[7, "wwww"] == F(5, 34432)
        if d == 3:
            assert rows[7, "wab"] == rows[7, "wd"] == F(41415, 434) * F(fac(3), 8)
            assert weights(n, p, 7, 1, 7) == (
                150,
                (23, 14, 14, 8, 8, 52),
                (16, 7, 7, 15, 15, 46),
            )
            assert n + 2 - 2 * (p - 7) >= 6
        print(
            "SO",
            n,
            "power",
            p,
            "pure coefficient",
            -F(1, 4),
            "coefficient on W(7,4)",
            rows[7, "wwww"] / pairing(7, 0),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for row in CASES:
        verify_minor(*row)
    compare_coefficients()
    seventh()
    check_pairs()
    direct_words()
