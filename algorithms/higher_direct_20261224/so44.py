"""SO(44) at level 144. Paired rows, no claim of full earlier rank at grade 13."""

from fractions import Fraction as F
from math import factorial as fac

import sympy as sy

from seventh import matrix
from planes import weights
import axial_planes as pl


def paired(top):
    inputs = [
        (j, w, t)
        for j in range(9, top + 1)
        for t in (0, 1)
        for w in range(1 + min(2 * j - 18 - 3 * t, j - 3 * t, 21 - j - t))
    ]
    keys = [
        (s, i, h)
        for s in range(0, top + 1, 2)
        for i in range(s // 2 + 1)
        for h in (0, 1)
        if 2 * i + 6 * h <= s
    ]
    assert all(21 - s >= i + 2 * h for s, i, h in keys)
    assert keys[:3] == [(0, 0, 0), (2, 0, 0), (2, 1, 0)]
    for j, w, t in inputs:
        m = 21 - j - w - t
        delta = 2 * j - 18 - w - 3 * t
        assert m >= 0 and delta >= 0 and 3 * j + 6 + m - 2 * t == 45 + delta
    A = matrix(18, 4, inputs, keys)
    # Independent polynomial multiplication at fixed integer parameters.
    x, b = sy.symbols("x b")
    cubic = (
        -9 * b**2
        - 4 * x**2
        + 14 * x**2 * b
        - 10 * x**4 / 3
        + 14 * x * b
        - 25 * x**3 / 3
    )
    for col, (j, w, t) in enumerate(inputs):
        q = sy.Poly(
            (1 + 2 * x) ** (2 * j - 18 - w - 3 * t)
            * (1 + x) ** (21 - j - w - t)
            * (b - x - 2 * x**2 / 3) ** w,
            x,
            b,
        )
        parts = (q * sy.Poly(cubic, x, b), q) if t else (q, sy.Poly(0, x, b))
        for row, (s, i, h) in enumerate(keys):
            assert A[row, col] == (parts[h].nth(j - s, i) if j >= s else 0)
    rs = [A[first:, :].to_DM().rank() for first in (3, 1, 0)]
    print("Through grade", top, A.shape, "ranks at s >= 4, 2, 0", rs)
    return inputs, A, rs


def main():
    assert 42 - 23 - 2 == 17 and 2 * 23 - 42 == 4
    assert 2 * 24 == 48 and 22 - 6 >= 7
    for i, label in enumerate([(), ("Y2LM",)]):
        m = 19 - i
        val = pl.scale(pl.raw("w" * i, 2, 24, 44), F(fac(m), 2**m))
        assert val == {label: 2**19}
    rows, A, rs = paired(13)
    assert A.shape == (38, 37) and rs == [35, 36, 36]
    G = A[:, [k for k, r in enumerate(rows) if r != (13, 8, 0)]]
    (v,) = G[3:, :].nullspace()
    v = v / (G[1, :] * v)[0]
    residue = G * v
    assert residue[0] == sy.Rational(1378131167898727603, 3425186805743095700)
    assert residue[1] == 1 and residue[2] == sy.Rational(
        97036254470623698, 171259340287154785
    )
    assert residue[3:, :].is_zero_matrix
    assert any(u for r, u in zip([r for r in rows if r != (13, 8, 0)], v) if r[0] == 13)
    print("Normalized residue", list(residue[:3, :]))
    rows, A, rs = paired(14)
    assert A.shape == (51, 52) and rs == [48, 50, 51]
    kept = [k for k, r in enumerate(rows) if r != (13, 8, 0)]
    B = A[:, kept]
    det = B.to_DM().det()
    assert det == 224544476382510197314619965440
    test = sy.eye(51)[:, :3]
    solutions = B.inv()[:, :3]
    assert B * solutions == test
    assert all(
        any(solutions[k, i] for k, index in enumerate(kept) if rows[index][0] == 14)
        for i in range(3)
    )
    print("Grade fourteen minor", det, "three low columns isolated")
    assert weights(44, 24, 14, 0, 0) == (
        144,
        (14, 14, 14, 10, 10, 61),
        (0, 0, 0, 24, 24, 48),
    )
    for j in (13, 14):
        level, source, _ = weights(44, 24, j, 0, 0)
        target = (2, 2, 2, 22, 22, 50)
        r = j - 2
        assert level == 144 and tuple(v - u for u, v in zip(source, target)) == (
            -r,
            -r,
            -r,
            r,
            r,
            1 - r,
        )
    print("First incoming orders, pure in {13,14}, mixed in {11,12}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
