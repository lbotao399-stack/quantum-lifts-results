"""Checks of the local detectors, polynomial splitting and the global trace signs."""

from fractions import Fraction
import gzip
from itertools import combinations, permutations, product
import json
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent
SU = HERE.parent / "su_quantum_20261221/singlet"


def seed(p):
    with gzip.open(SU / f"witness-{p}.json.gz") as f:
        w = json.load(f)
    a, b = w["functional"], w["image"]
    assert len(a) == len(b) == 1481
    x = sum(i * j for i, j in zip(a, b, strict=True)) % p
    assert x == w["values"][0] != 0
    return -x % p


def mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def characteristic(values):
    c = [1]
    for x in values:
        c = mul(c, [1, -x])
    return c


def linearize(factors, signed):
    # Take a formal first variation of each independent block coefficient.
    columns = []
    for pos, p in enumerate(factors):
        for k in range(1, len(p)):
            c = [1]
            v = [0]
            for j, q in enumerate(factors):
                u = [int(pos == j and i == k) for i in range(len(q))]
                for reverse in range(1 + signed):
                    q0 = [(-1) ** (i * reverse) * x for i, x in enumerate(q)]
                    u0 = [(-1) ** (i * reverse) * x for i, x in enumerate(u)]
                    v = [x + y for x, y in zip(mul(v, q0), mul(c, u0), strict=True)]
                    c = mul(c, q0)
            if signed:
                assert not any(v[1::2])
            columns.append(v[1 + signed :: 1 + signed])
    return list(zip(*columns, strict=True))


def determinant(M):
    b = [list(row) for row in M]
    n = len(b)
    assert all(len(row) == n for row in b)
    sign = last = 1
    for i in range(n - 1):
        r = next((j for j in range(i, n) if b[j][i]), None)
        if r is None:
            return 0
        if r != i:
            b[r], b[i] = b[i], b[r]
            sign = -sign
        pivot = b[i][i]
        for k in range(i + 1, n):
            for j in range(i + 1, n):
                q = b[k][j] * pivot - b[k][i] * b[i][j]
                assert q % last == 0
                b[k][j] = q // last
        last = pivot
    return sign * b[-1][-1]


def roots(x, m, family):
    # First m consecutive triples use ordinary type A. All remaining slots are single.
    signed = family != "A"
    df = 2 if family == "C" else 1
    a = b = 1
    for i, y in enumerate(x):
        if signed:
            a *= df * y
            if i >= 3 * m:
                b *= df * y
        for j in range(i + 1, len(x)):
            if signed:
                a *= y + x[j]
            if not (i < 3 * m and i // 3 == j // 3):
                a *= y - x[j]
            if i >= 3 * m:
                b *= y * y - x[j] * x[j] if signed else y - x[j]
    return a, b


def orbits(ids, m):
    if not m:
        yield from permutations(ids)
        return
    for u in combinations(ids, 3):
        for rest in orbits([j for j in ids if j not in u], m - 1):
            yield u + rest


def signs(H, m, family, e):
    n = len(H)
    s = n - 3 * m
    signed = family != "A"
    R, D = roots(H, m, family)
    assert R * D
    count = alive = wrong = right = 0
    for pick in orbits(list(range(n)), m):
        for sign in product((1, -1), repeat=n) if signed else [(1,) * n]:
            count += 1
            x = tuple(t * H[i] for t, i in zip(sign, pick, strict=True))
            a, b = roots(x, m, family)
            if not a:
                continue
            alive += 1
            groups = pick[: 3 * m : 3]
            assert sorted(groups) == list(range(0, 3 * m, 3))
            assert abs(a) == abs(R) and abs(b) == abs(D)
            swap = (-1) ** sum(
                x > y for i, x in enumerate(groups) for y in groups[i + 1 :]
            )
            # X is charge-conjugation even and odd in statistics.
            right += swap * (a // R) ** e * (b // D)
            wrong += swap * (a // R) ** (e + 1) * (b // D)
    assert count == factorial(n) * 2 ** (n * signed) // 6**m
    assert right == alive == factorial(m) * factorial(s) * 2 ** ((m + s) * signed)
    if m >= 2:
        assert wrong == 0
    return R, D, count, right, wrong


def exponents(m):
    # Lift the m singlets separately before multiplying them.
    P = 12
    h = 7
    kernel = P + P - h + 1
    cost = [0, 1]
    for j in range(2, P + 1):
        cost.append(1 + max(cost[k] + cost[j - k] for k in range(1, j)))
    assert cost[P] == 2 * P - 1
    lift = m * (kernel + cost[P])
    assert lift == 41 * m
    e = lift + 1
    return e + (1 - e % 2)


def check(family, centres, extra):
    m = len(centres)
    values = [(x,) * 3 for x in centres] + [(x,) for x in extra]
    H = sum(values, ())
    n = len(H)
    assert family != "A" or sum(H) == 0
    e = exponents(m)
    R, D, total, alive, killed = signs(H, m, family, e)
    M = linearize([characteristic(v) for v in values], family != "A")
    det = determinant(M)
    assert abs(det) == abs(R) * (2**n if family == "B" else 1)
    # Merging two triples forces a zero even on the labelled slice.
    collapsed = [values[0], values[0], *values[2:]]
    assert not determinant(
        linearize([characteristic(v) for v in collapsed], family != "A")
    )
    degree = n * (n - 1) // 2 if family == "A" else n * n
    spectator = len(extra) * (len(extra) - 1) // 2 if family == "A" else len(extra) ** 2
    k = e * (degree - 3 * m) + spectator
    j = 36 * m + 2 * k
    print(
        family,
        n,
        "m",
        m,
        "Jacobian",
        det,
        "assignments",
        total,
        "nonzero",
        alive,
        "wrong parity",
        killed,
        "e",
        e,
        "level",
        j,
    )
    for r in (0, m):
        theta = 3 * m - r
        Y = 10 * m + k - r
        dots = 3 * m + r
        assert Y - theta - k == 7 * m and 2 * (theta + dots) == 12 * m
        assert 2 * (3 * theta + k + 2 * dots) + 2 * dots == j
        assert 3 * theta + k + 2 * dots - Y == 5 * m
    if family == "A" and n == 6:
        assert j == 1566 and k == 747 and e == 83
        for p in (251, 239):
            residue = alive * pow(R, e, p) * D * pow(seed(p), m, p) % p
            assert residue == {251: 127, 239: 233}[p]
            print("SU6", p, "local residual", seed(p), "signed tensor pairing", residue)
            # Also recover the earlier bound by taking extra powers of R before tracing.
            assert (153 - e) * 9 == 2 * 315
            assert (
                alive * pow(R, 153, p) * D * pow(seed(p), m, p) % p
                == {251: 203, 239: 217}[p]
            )


def ringproduct(blocks, limit, signed):
    # Bivariate input. The outer variable counts transverse cost, the inner one
    # is the characteristic variable in descending order.
    c = [[1]] + [[0] for _ in range(limit)]
    for b in blocks:
        for rev in range(signed + 1):
            q = [[x * (-1) ** (i * rev) for i, x in enumerate(row)] for row in b]
            u = []
            for j in range(limit + 1):
                w = [0] * (len(c[0]) + len(q[0]) - 1)
                for step in range(j + 1):
                    if not any(q[step]) or not any(c[j - step]):
                        continue
                    a = mul(c[j - step], q[step])
                    w = [x + y for x, y in zip(w, a, strict=True)]
                u.append(w)
            c = u
    return [r[1 + signed :: 1 + signed] for r in c]


def series_test(signed):
    # Direct coefficient recovery using Cramer's rule on the two triple blocks.
    H = (1, 2) if signed else (-1, 1)
    order = 24
    a = []
    for i, h in enumerate(H):
        rows = [characteristic([h] * 3)]
        for j in range(1, order + 1):
            rows.append([0, (-1) ** i * j, 2 * j - i, 3 * j + 1 + i])
        a.append(rows)
    out = ringproduct(a, order, signed)
    M = linearize([v[0] for v in a], signed)
    det = determinant(M)
    b = [[v[0]] + [[0] * 4 for _ in range(order)] for v in a]
    for d in range(1, order + 1):
        known = ringproduct(b, d, signed)[d]
        rhs = [x - y for x, y in zip(out[d], known, strict=True)]
        for j in range(6):
            test = [list(row) for row in M]
            for i, row in enumerate(test):
                row[j] = rhs[i]
            z = Fraction(determinant(test), det)
            assert z.denominator == 1
            b[j // 3][d][j % 3 + 1] = int(z)
    assert a == b
    print("degree-24 recovery", "signed" if signed else "unitary", "OK")


def main():
    for m in range(1, 33):
        assert exponents(m) == 41 * m + 1 + m % 2
    check("A", (-1, 1), ())
    check("A", (-1, 1), (-2, 2))
    check("A", (-4, 1, 3), ())
    for signed in ("B", "C"):
        check(signed, (1, 2), ())
        check(signed, (1, 2), (3,))
    series_test(False)
    series_test(True)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    main()
