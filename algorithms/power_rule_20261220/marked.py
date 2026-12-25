"""Exact divided determinant rows and native chain coefficients for the three tests."""

from fractions import Fraction as F
from math import factorial as fac, comb
import argparse
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "orthogonal_descent_20261219"
sys.path.insert(0, str(PREVIOUS))

CASES = ((53, 45, 5), (62, 53, 5), (73, 62, 7))


def pairing(r):
    return fac(r) * fac(r + 1) * fac(r + 2) // 2


def positions(c, d, R):
    rows = [
        (r, w)
        for r in range((c + 1) // 2, R + 1)
        for w in range(1 + min(2 * r - c, c + d - 1 - r, r))
    ]
    columns = [
        (s, i)
        for s in range(0, R + 1, 2)
        for i in range(1 + min(s // 2, c + d - 1 - s))
    ]
    return rows, columns


def entry(c, d, r, w, s, i):
    delta = 2 * r - c - w
    m = c + d - 1 - r - w
    assert min(m, delta, w) >= 0
    k = r - s - w + i
    if k < 0 or i > w:
        return F()
    return (
        (-1) ** (w - i)
        * comb(w, i)
        * sum(
            (
                2**j
                * comb(delta, j)
                * comb(m, ell)
                * comb(w - i, k - j - ell)
                * F(2, 3) ** (k - j - ell)
                for j in range(min(k, delta) + 1)
                for ell in range(min(k - j, m) + 1)
            ),
            F(),
        )
    )


def matrix(c, d, rows, columns):
    return [[entry(c, d, *row, *col) for col in columns] for row in rows]


def eliminate(A, rhs=None):
    a = [list(row) for row in A]
    n = len(a[0])
    if rhs is not None:
        assert len(a) == n == len(rhs)
        for row, z in zip(a, rhs):
            row.append(F(z))
    rank, det = 0, F(1)
    for j in range(n):
        i = next((k for k in range(rank, len(a)) if a[k][j]), None)
        if i is None:
            det = 0
            continue
        if rank != i:
            a[i], a[rank] = a[rank], a[i]
            det = -det
        p = a[rank][j]
        det *= p
        a[rank] = [x / p for x in a[rank]]
        for k, b in enumerate(a):
            if k != rank and b[j]:
                a[k] = [x - b[j] * y for x, y in zip(b, a[rank])]
        rank += 1
    if rhs is not None:
        assert rank == n and det
        return [row[-1] for row in a], det
    return rank, det


def small_minor(c, R):
    origin = 1 if c == 6 else 3
    rows, cols = positions(c, origin, R)
    if c == 9:
        rows.remove((7, 0))
    assert len(rows) == len(cols)
    # A permutation term has degree at most sum(r-w)-sum(s-i).
    degree = sum(r - w for r, w in rows) - sum(s - i for s, i in cols)
    values = [
        eliminate(matrix(c, d, rows, cols))[1]
        for d in range(origin, origin + degree + 1)
    ]
    delta = []
    while values:
        delta.append(values[0])
        values = [v - u for u, v in zip(values, values[1:])]
    assert delta[0] and all(delta[0] * x >= 0 for x in delta)
    return (
        rows,
        cols,
        dict(
            origin=origin,
            rows=rows,
            degree=degree,
            forward_differences=list(map(str, delta)),
        ),
    )


def case(N, p, R):
    from cartan_rank import report

    c = N - p - 2
    d = 2 * p - N
    rows, cols = positions(c, d, R)
    small, tests, minor = small_minor(c, R)
    assert tests == cols
    A = matrix(c, d, rows, cols)
    B = matrix(c, d, small, cols)
    wts, det = eliminate(list(zip(*B)), [1] + [0] * (len(cols) - 1))
    assert det == sum(
        comb(d - minor["origin"], i) * F(a)
        for i, a in enumerate(minor["forward_differences"])
    )
    assert [sum(x * y for x, y in zip(wts, col)) for col in zip(*B)] == [1] + [0] * (
        len(cols) - 1
    )
    full = eliminate(A)[0]
    positive = eliminate([row[1:] for row in A])[0]
    assert full == positive + 1 == len(cols)
    chain = []
    for (r, w), coefficient in zip(small, wts):
        m = p - 3 - r - w
        scale = F(fac(w) * fac(m), 2**m * pairing(r))
        assert 3 * r + 6 + m == N + 1 + 2 * r - c - w
        assert 3 * r + 6 + m > N
        assert 2 * p + r == 3 * r + 6 + 2 * (m + w)
        chain.append(
            dict(
                r=r,
                w=w,
                m=m,
                hbar=R - r,
                divided=str(coefficient),
                native=str(coefficient * scale),
            )
        )
    assert any(a["r"] == R and F(a["native"]) for a in chain)
    first = next(F(a["native"]) for a in chain if a["r"] == R and F(a["native"]))
    lower = report(N, p, R - 1)
    assert lower["upper"] == lower["lower"] == {6: 5, 7: 2, 9: 13}[c]
    assert all(
        r["upper"] == r["ordered_lower"] and r["poles"] == 0 for r in lower["defects"]
    )
    odd = {6: [d + 2], 7: [], 9: [d + 5, d + 2]}[c]
    assert all(x > 0 for x in odd)
    print(
        N,
        p,
        c,
        d,
        R,
        len(rows),
        full,
        positive,
        "det",
        det,
        "earlier",
        lower["upper"],
        odd,
        flush=True,
    )
    return dict(
        N=N,
        p=p,
        c=c,
        d=d,
        j=6 * p,
        order=R,
        source_length=2 * p + R - 1,
        source_weight=[p - R, p - R, R, R, R],
        rows=rows,
        columns=cols,
        positive_rank=positive,
        full_rank=full,
        entries=[list(map(str, row)) for row in A],
        minor=minor,
        determinant=str(det),
        chain=chain,
        pure_pairing="1/4",
        differential="-1/4",
        first_top_coefficient=str(first),
        unit_first_top_differential=str(-F(1, 4) / first),
        earlier_even=lower,
        earlier_odd=odd,
    )


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    for path in [Path(__file__), PREVIOUS / "poles.py", PREVIOUS / "cartan_rank.py"]:
        print(hashlib.sha256(path.read_bytes()).hexdigest(), path.name)
    results = [case(*args) for args in CASES]
    out = HERE / "tests.json"
    raw = (json.dumps(results, sort_keys=True, indent=2) + "\n").encode()
    if args.record:
        out.write_bytes(raw)
    assert out.read_bytes() == raw
    print(hashlib.sha256(raw).hexdigest(), out.name)
    print("ALL THREE NATIVE CHAINS AND POLYNOMIAL MINORS PASSED")


if __name__ == "__main__":
    main()
