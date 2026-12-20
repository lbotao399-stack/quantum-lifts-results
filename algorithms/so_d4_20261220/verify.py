"""Exact closed-form and shear checks of the fourth-order terminal chain."""

from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
ORTH = HERE.parent / "orthogonal_descent_20261219"
sys.path.insert(0, str(ORTH))
from moments import Evaluation


def detnorm(r):
    return factorial(r) * factorial(r + 1) * factorial(r + 2) // 2


def conv(a, b):
    return [sum(a[i] * b[j - i] for i in range(j + 1)) for j in range(5)]


def raised(a, n):
    z = [1, 0, 0, 0, 0]
    for _ in range(n):
        z = conv(z, a)
    return z


def exp(a):
    assert a[0] == 0
    result = [1]
    for k in range(1, 5):
        result.append(F(sum(i * a[i] * result[k - i] for i in range(1, k + 1)), k))
    return result


def shear(N, full):
    ev = Evaluation(N)
    if full:
        count = ev.check()
        print("shear check", N, count)
    A, C, g, J = [0], [1], [1], [0]
    for j in range(1, 4):
        mixed, marked = ev.log(j, 0)
        A.append(ev.log(j, 1))
        C.append(marked)
        g.append(F(mixed, 2))
        # A pure word has j copies of H among 3j positions.
        J.append(-F(mixed, 6))
    assert A == [0, 4 - 2 * N, 32 - 10 * N, F(928 - 224 * N, 3)]
    assert C == [1, 4, 28, 240]
    assert g == [1, 3, 20, 168]
    assert J == [0, -1, F(-20, 3), -56]
    return A, C, g, J


def scalar(m):
    # B is the half trace form in H,E,F. Q=tr(X^t X B).
    # D_2-divided pairings of Q^3, Q e_2(X^t X B), det(X^t X B).
    q3, qe, z = (F(-1, 4) * F(k, detnorm(2)) for k in (6 * 6 * 8, 9 * 24, 144))
    # det((1+yQ)I+2y X^t X B) * (1+yQ)^m * exp(-Q/2) / 4
    # Select the three quadratic factors. The terms carrying e_2 and
    # det are separate. The y^k coefficient with k>3 is zero.
    row = []
    for k in range(4):
        x = comb(m + 3, k) + (2 * comb(m + 2, k - 1) if k else 0)
        y = 4 * comb(m + 1, k - 2) if k >= 2 else 0
        row.append(
            F(-1, 2) ** (3 - k)
            * (x * q3 + y * qe + (8 * z if k == 3 else 0))
            / factorial(3 - k)
            / 4
        )
    return row


def pure(d, table):
    A, C, g, J = (v + [0] for v in table)
    # The order-four entry uses at least three positive powers from J.
    common = conv(exp(A), raised(C, 3))
    values = [conv(common, raised(g, m))[3] for m in (d + 1, d)]
    values.append(F(conv(conv(common, raised(g, d - 3)), raised(J, 3))[4], 6))
    assert values == [
        F(d * (d + 1) * (d + 5), 6),
        F(d * (d - 1) * (d - 2), 6),
        -F(d - 1, 6),
    ]
    return [v / 4 for v in values]


def check(d, tab):
    N, p = 14 + d, 7 + d
    # All lower defects, and all finite degrees including the cubic marking.
    assert [p + 2 * r + 2 - N for r in range(4)] == [-5, -3, -1, 1]
    degrees = [3 * r + m + 6 for r, m in ((3, d + 1), (3, d), (4, d - 3))]
    assert degrees == [N + 2, N + 1, N + 1]
    u, v = scalar(d + 2), scalar(d + 1)
    assert u[0] * v[1] - u[1] * v[0] == F(1, 24576)
    A, B, W = pure(d, tab)
    rows = [
        [x * (d + 3) for x in u] + [A],
        [x * d for x in v] + [B],
        [(y - x) / 6 for x, y in zip(u, v)] + [W],
    ]
    f = F(1, 6 * (d + 3))
    h = -F(1, 6 * d)
    result = [f * a + h * b + w for a, b, w in zip(*rows)]
    assert result == [0, 0, 0, 0, F(1, 12 * (d + 3))]
    # Undo the row multipliers. The unmodified leading row is W.
    weights = [F(2**m, factorial(m)) for m in (d + 1, d, d - 3)]
    raw = [[z * x for x in row] for z, row in zip(weights, rows)]
    a, b = (
        detnorm(4) * weights[2] * x / (detnorm(3) * z) for z, x in zip(weights, (f, h))
    )
    residue = [
        a * detnorm(3) * i + b * detnorm(3) * j + detnorm(4) * k
        for i, j, k in zip(*raw)
    ]
    assert residue[:4] == [0] * 4
    assert residue[4] == F(2 ** (d - 3) * detnorm(4), 12 * (d + 3) * factorial(d - 3))
    if d == 3:
        assert [a, b, -residue[4]] == [5, -5, -14400]
        assert raw[0][0] * raw[1][1] - raw[0][1] * raw[1][0] == F(1, 1536)
        print(
            json.dumps(
                dict(
                    N=N,
                    p=p,
                    rows=[list(map(str, r)) for r in raw],
                    corrections=list(map(str, (a, b))),
                    differential=str(-residue[4]),
                ),
                indent=2,
            )
        )


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for file in [
        Path(__file__),
        ORTH / "moments.py",
        ORTH / "RELATIONS.md",
        ORTH / "FIRST.md",
        ORTH / "THIRD.md",
        ORTH / "RESOLVENT.md",
        HERE.parent / "n4_d2_20261219/WARD.md",
        HERE.parent / "pro_discovery_20261211/CARTAN_IMAGE_THEOREM.md",
        HERE.parent / "higher_lifts_20261211/ORDERED_RELATION_PROOF.md",
        HERE.parent / "structural_reduction_20261204/SFT_STRAIGHTENING.md",
        HERE.parent / "orthogonal_multiplicity_20261212/CONGRUENCE.md",
    ]:
        print(
            hashlib.sha256(file.read_bytes()).hexdigest(),
            file.relative_to(HERE.parents[1]),
        )
    assert [detnorm(j) for j in (2, 3, 4)] == [144, 8640, 1036800]
    cases = [shear(N, N == 17) for N in (17, 18)]
    for d in range(3, 82):
        # The scalar cut is affine in N, all other recursions are independent of it.
        tab = [[x + (d - 3) * (y - x) for x, y in zip(a, b)] for a, b in zip(*cases)]
        check(d, tab)
    print("79 exact row specializations, d=3,...,81")
    print("FOURTH ORDER SHEAR AND DETERMINANT CHECK PASSED")


if __name__ == "__main__":
    main()
