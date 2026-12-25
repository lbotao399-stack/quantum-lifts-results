"""All pure SO powers. Exclude first order eight and test the adjacent ninth maps."""

import itertools
import os
import subprocess
from collections import Counter
from fractions import Fraction as F
from math import factorial as fac
from pathlib import Path
from tempfile import TemporaryDirectory

import sympy as sy

from seventh import entries
from planes import weights, convolution
import axial_tests as ax
import poles
from axial_tests import plus, mul, det, powers
from cartan_rank import report
from ninth_checks import polarization

HERE = Path(__file__).resolve().parent
ORTHOGONAL = HERE.parent / "orthogonal_descent_20261219"


def exact_inputs():
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "moments"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-O3",
                "-std=c++17",
                "-fsanitize=signed-integer-overflow",
                "-fno-sanitize-recover=signed-integer-overflow",
                str(ORTHOGONAL / "axial_moments.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        previous = None
        for extra in ([], ["audit"]):
            low, top = [
                subprocess.check_output([str(exe), mode, *extra], text=True)
                for mode in ("low", "top")
            ]
            selected = low + "".join(
                line for line in top.splitlines(True) if line.startswith("3 ")
            )
            if previous is not None:
                assert previous == selected
            previous = selected
    return previous


def probe(data, d, s):
    # The sixth-grade tests use all centered moment types of weight <= 3.
    # The fourth-grade test uses the scalar quadratic and one scalar quartic.
    # ax.weight is twice the weight in the text.
    ax.LOW = s == 6
    logs = ax.momentlogs(data, 26 + d)

    def take(name):
        return {
            (j, m): v
            for (j, m), v in logs[name].items()
            if j <= (2 if s == 6 else 3)
            and ax.weight(m) <= (6 if s == 6 else 4)
            and (s == 6 or all(a[0] == "T" for a in m))
        }

    C, D = {}, {}
    for i, j in itertools.product(range(4), repeat=2):
        ij = str(min(i, j)) + str(max(i, j))
        C[i, j] = plus(take(ij), mul(-1, take("L" + str(i)), take("M" + str(j))))
        D[i, j] = plus(
            take("D" + ij),
            mul(-1, take("DL" + str(i)), take("M" + str(j))),
            mul(-1, take("L" + str(i)), take("DM" + str(j))),
        )
    # Base exponential, except the elementary T2.
    E = 1
    H = {k: v for k, v in take("TL").items() if k[0] or ax.weight(k[1])}
    for j, v in enumerate(powers(H, 5)[1:], 1):
        E = plus(E, mul(v, F(1, fac(j))))
    c3 = det(C, range(3))
    c4 = det(C, range(4))
    ds = plus(
        *(
            det({(i, j): C[i, j] if i != u else D[i, j] for i, j in C}, range(3))
            for u in range(3)
        )
    )
    P = mul(E, c3)
    Ps = mul(E, plus(ds, mul(c3, take("TD"))))
    Pa = mul(E, c4)
    w = powers(take("J"), 5)
    t = powers(take("G"), d + 4)

    def row(j, sig):
        # Normalized by w! m! / 2^m. Letters a,b are the two odd paths,
        # d the mixed cubic and s the scalar cubic.
        k = sig.count("w")
        m = d + 10 - j - k - int("d" in sig or "a" in sig)
        assert m >= 0
        weight = mul(w[k], t[m])
        if "s" in sig:
            r = mul(weight, Ps)
            if k:
                r = plus(r, mul(k, w[k - 1], take("DJ"), t[m], P))
            if m:
                r = plus(r, mul(m, w[k], take("DG"), t[m - 1], P))
        elif "d" in sig:
            r = mul(weight, take("D"), P)
        elif "a" in sig:
            r = mul(weight, Pa)
        else:
            r = mul(weight, P)
        return {
            key: v for key, v in r.items() if key[0] == j - s and ax.weight(key[1]) <= 6
        }

    return row


def corrected(d):
    """The single residual involving the scalar cubic, after six-grade tests."""
    if d == 1:
        return {
            (6, ""): -F(9, 4),
            (6, "w"): -F(55, 12),
            (7, "ww"): -F(1, 4),
            (7, "s"): F(1, 8),
            (7, "d"): -F(13, 12),
            (7, "ws"): F(3, 4),
            (7, "ab"): -F(1, 3),
            (7, "www"): -F(13, 2),
            (8, "wwd"): F(13, 4),
            (8, "wwws"): -F(3, 4),
            (8, "wwab"): 1,
        }
    return {
        (6, ""): F(54, (d + 2) * (d + 5)),
        (6, "w"): F(6 * (47 * d * d + 321 * d + 420), d * (d + 2) * (d + 3) * (d + 5)),
        (7, "ww"): F(18 * (7 - d), d * (d + 3)),
        (7, "s"): -F(3, (d + 2) * (d + 5)),
        (7, "d"): F(3, d + 2),
        (7, "ws"): -F(3, d + 2),
        (7, "www"): F(6 * (2 * d + 7), d),
        (8, "wwww"): 12,
        (8, "wwd"): -3,
        (8, "wwws"): 1,
    }


def actual(data, d, s):
    row = probe(data, d, s)
    v = plus(
        *(mul(c * (-2) ** (j - s), row(j, t)) for (j, t), c in corrected(d).items())
    )
    y = Counter()
    for (j, m), val in v.items():
        keys, b = ax.project(s, m)
        for i, w in enumerate(b):
            y[keys, i] += w * val
    return {k: b for k, b in y.items() if b}


def regularity():
    # Two columns of the pole calculation. k holds the mixed quadratic.
    h, d, t, ab, f = sy.symbols("h d t ab f")
    m = d + 2
    scalar = -(h**-4) + f * h**-3
    singles = (4 * h**-4 - 3 * f * h**-3) ** 2 * ab
    k = -2 * t / h**2 + (12 * h**-4 - 6 * f * h**-3) * ab
    # Factor out t^(m-2). Here ab denotes a square-zero product.
    mixed = t - 2 * (m - 1) * ab / h**2
    top = [
        sy.expand(v * mixed).coeff(ab).coeff(t)
        for v in (scalar * singles, scalar**2 * k)
    ]
    minor = sy.Matrix(
        [[v.coeff(h, -12) for v in top], [v.coeff(h, -11).coeff(f) for v in top]]
    )
    assert sy.expand(minor.det()) == 32 - 32 * m
    print("pole minor", minor.tolist(), minor.det())


def dimensions():
    for c, d, upper, lower in [
        (9, 1, 119, 119),
        (9, 2, 190, 190),
        (11, 1, 74, 73),
        (11, 2, 78, 76),
        (11, 3, 83, 80),
        (11, 4, 83, 80),
        (12, 1, 33, 33),
        (12, 2, 33, 33),
    ]:
        n, p = 2 * c + 4 + d, c + 2 + d
        bound = report(n, p, 8)
        assert (bound["upper"], bound["lower"]) == (upper, lower)
        assert all(
            v["ordered_lower"] == v["upper"]
            for v in bound["defects"]
            if c != 11 or v["defect"] != 5
        )
        if c == 11:
            fifth = bound["defects"][5]
            assert fifth["poles"] == 2 and fifth["contracts"] == (47 if d < 3 else 52)
        print("c", c, "d", d, "grade eight", upper, lower)
    # Direct angular polarization of all types needed at grade six.
    sizes = []
    for e in range(4):
        count = 0
        for typ in poles.types(e, 4):
            dimension = sum(poles.singlet(typ).values())
            assert polarization(typ) == dimension
            assert sum(n for n, g in typ) <= 6 and sum(g for n, g in typ) <= 6
            count += dimension
        sizes.append(count)
    assert sizes == [1, 1, 3, 8]
    print("grade six polarizations", sizes)


def residual(d):
    # Row conventions of SEVENTH. At d=2 the null vector kills the pure
    # column too. Above d=2 the indicated positive minor is nonsingular.
    cols = [
        (s, i, h)
        for s in (0, 2, 4, 6, 8)
        for i in range(1 + s // 2)
        for h in (0, 1)
        if 2 * i + 6 * h <= s
    ]

    def row(j, w, t):
        return sy.Matrix(entries(11, d, (j, w, t), cols))

    rows = (
        [row(6, w, 0) for w in range(2)]
        + [row(7, w, 0) for w in range(4)]
        + [row(7, 0, 1)]
    )
    if d >= 2:
        rows.append(row(8, 2, 1) + 9 * row(8, 4, 0))
    if d >= 3:
        rows.append(row(8, 5, 0))
    M = sy.Matrix.hstack(*rows)
    assert M[11:, :] == sy.zeros(len(cols) - 11, M.cols)
    if d <= 2:
        a = M[1:8, :7].det()
        assert a == (80 if d == 1 else sy.Rational(505120, 9))
        if d == 2:
            assert M * sy.Matrix([-1, -10, 1, 10, 28, 76, -1, 4]) == sy.zeros(M.rows, 1)
        return a
    poly = (
        6 * d**7
        + 189 * d**6
        + 1828 * d**5
        + 6292 * d**4
        + 3218 * d**3
        - 18031 * d**2
        - 17862 * d
        + 8100
    )
    observed = sy.Rational(M[1:10, :].to_DM().det())
    assert observed == F(-d * (d - 2) * (d + 2) ** 2 * (d + 3) * poly, 405)
    return observed


def order_eight():
    regularity()
    dimensions()
    print("positive minors at d = 1, 2, 3", *[residual(i) for i in (1, 2, 3)])
    assert all(residual(d) < 0 for d in range(3, 18))
    d = sy.Symbol("d")
    p = (
        6 * d**7
        + 189 * d**6
        + 1828 * d**5
        + 6292 * d**4
        + 3218 * d**3
        - 18031 * d**2
        - 17862 * d
        + 8100
    )
    assert all(v > 0 for v in sy.Poly(p.subs(d, d + 3), d).all_coeffs())


def ninth(c, start):
    rows = [
        (j, w, 0) for j in range(6, 10) for w in range(1 + min(2 * j - c, c + 2 - j))
    ][:15]
    cols = [(s, i, 0) for s in range(0, 9, 2) for i in range(s // 2 + 1)]
    assert len(rows) == len(cols) == 15
    degree = sum(j - w for j, w, t in rows) - sum(s - i for s, i, h in cols)
    assert degree == {11: 30, 12: 33}[c]
    values = []
    for d in range(3, start + degree + 1):
        M = sy.Matrix([entries(c, d, row, cols) for row in rows]).T
        values.append(sy.Rational(M.to_DM().det()))
        if d == 3:
            ans = M.inv() * sy.eye(15)[:, 0]
            assert any(x and j == 9 for x, (j, w, t) in zip(ans, rows))
    assert values[0] == {11: -4524784320, 12: 242278400}[c] and all(values)
    a = values[start - 3 :]
    while a:
        assert a[0] * values[start - 3] >= 0
        a = [y - x for x, y in zip(a, a[1:])]
    print("c", c, "ninth determinant at 3", values[0], "one sign from", start)
    if c == 12:
        for d in range(3, 7):
            x = convolution(2, d + 4, 0)
            y = convolution(0, d + 5, 0)
            assert x[1, 0] == d + 8
            assert x[3, 0] - (d + 8) * y[2, 0] == -F((d + 4) * (d * d + 11 * d + 27), 3)
    n, p = 2 * c + 7, c + 5
    assert n + 2 - 2 * (p - 9) >= 6
    print("SO", n + 2, *weights(n, p, 9, 1, 9), "free coefficient", 2**7)


def trace_check():
    data = exact_inputs()
    for d in range(1, 17):
        assert not actual(data, d, 6)
        val = actual(data, d, 4)
        assert set(val) <= {((), 0), (("T4",), 0)}
        y = val.get((("T4",), 0), 0) + 10 * val.get(((), 0), 0)
        assert y == (-F(1, 92160) if d == 1 else F(1, 11520 * (d + 5)))
        if d <= 3:
            print("quartic after grade-six subtraction", d, y)
    print("all grade-six contractions through weight three and the quartic test passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    order_eight()
    ninth(11, 8)
    ninth(12, 22)
    trace_check()
