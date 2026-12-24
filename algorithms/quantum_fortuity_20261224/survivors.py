"""Finite Weyl traces and independent Hilbert checks for the collision tests."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod


def roots(x, family, triple=False, zero=False):
    # For a triple retain the whole residual block. Otherwise omit just one root.
    size = 3 if triple else 2
    signed = family != "A"
    r = []
    for i, t in enumerate(x):
        if signed and (i < size if triple else not (zero and i == 0)):
            r.append(t * (2 if family == "C" else 1))
        for j in range(i + 1, len(x)):
            if triple and i >= size:
                continue
            if j >= size or zero:
                r.append(t - x[j])
            if signed:
                r.append(t + x[j])
    return len(r), prod(r)


def triple(family, n):
    signed = family != "A"
    s = n - 3
    residual = list(range(2, s + 2))
    # Select a regular point of the centre, with integral trace-zero entries.
    H = (
        [1] * 3 + residual
        if signed
        else [-sum(residual)] * 3 + [3 * v for v in residual]
    )
    degree, r = roots(H, family, True)
    assert r and (signed or sum(H) == 0)
    assert degree == (6 * (s + 1) if signed else 3 * s)
    stats = Counter()
    good = bad = 0
    for selected in combinations(range(n), 3):
        other = [i for i in range(n) if i not in selected]
        for signs in product((1, -1), repeat=3) if signed else [(1,) * 3]:
            x = [H[i] * e for i, e in zip(selected, signs, strict=True)] + [
                H[i] for i in other
            ]
            deg, c = roots(x, family, True)
            assert deg == degree
            shared = len(set(selected).intersection(range(3)))
            if not c:
                assert shared in (1, 2) or shared == 3 and len(set(signs)) == 2
                stats["split"] += 1
                continue
            if not shared:
                stats["spectators"] += 1
                continue
            assert shared == 3 and len(set(signs)) == 1
            stats["match"] += 1
            # A negative-conjugation seed gives the reversal sign.
            value = c**34 * signs[0]
            good += value * (sum(x[:3]) if signed else 1)
            bad += value
    assert sum(stats.values()) == comb(n, 3) * 2 ** (3 * signed)
    assert stats["match"] == 1 + signed
    assert stats["spectators"] == comb(s, 3) * 2 ** (3 * signed)
    assert good == r**34 * (6 if signed else 1)
    assert not signed or bad == 0
    k = 34 * degree + signed
    print(
        "triple",
        family,
        n,
        "k",
        k,
        "split",
        stats["split"],
        "other block",
        stats["spectators"],
        "match",
        stats["match"],
        "trace factor",
        good // r**34,
    )


def cosets(n, signed, zero):
    for ids in permutations(range(n)):
        if not zero and ids[0] > ids[1]:
            continue
        for eps in product((1, -1), repeat=n) if signed else [(1,) * n]:
            if zero and eps[0] < 0:
                continue
            yield ids, eps


def walls(family, n):
    signed = family != "A"
    walltypes = (False, True) if signed else (False,)
    m = n * n if signed else comb(n, 2)
    vals = []
    for fixed in walltypes:
        a = list(range(2, n))
        if fixed:
            H = [0] + list(range(1, n))
        elif signed:
            H = [1, 1] + a
        else:
            H = [-sum(a)] * 2 + [2 * t for t in a]
        d, r = roots(H, family, zero=fixed)
        assert d == m - 1 and r and (signed or sum(H) == 0)
        for tested in walltypes:
            total = count = found = 0
            for perm, eps in cosets(n, signed, tested):
                x = [H[i] * t for i, t in zip(perm, eps, strict=True)]
                m0, z = roots(x, family, zero=tested)
                assert d == m0
                count += 1
                if z:
                    assert fixed == tested and abs(z) == abs(r)
                    found += 1
                    total += z**66
            assert count == factorial(n) * 2 ** (n * signed) // 2
            normal = (
                factorial(n - 1) * 2 ** (n - 1)
                if fixed
                else factorial(n - 2) * 2 ** ((n - 1) * signed)
            )
            assert found == normal * (fixed == tested) and total == r**66 * found
            vals.append(found)
    print("walls", family, n, "k", 66 * (m - 1), "ordered coefficient matrix", *vals)


def coefficients(degrees, cap):
    a = [1] + [0] * cap
    for d in degrees:
        for i in range(d, cap + 1):
            a[i] += a[i - d]
    return a


@cache
def partitions(parts, d):
    # Independent recursion in the number of parts by transposing the diagram.
    if d == 0:
        return 1
    if parts == 0:
        return 0
    return sum(partitions(parts - 1, d - i * parts) for i in range(1 + d // parts))


def hilbert():
    for s in range(9):
        deg = list(range(1, s + 1))
        c = coefficients(deg, 32)
        assert c == [partitions(s, d) for d in range(33)]
        f = coefficients([2] + [2 * j for j in deg], 64)
        assert not any(f[1::2])
        assert f[::2] == [sum(c[: i + 1]) for i in range(33)]
    print("unitary degrees 0..6, s=3", *coefficients([1, 2, 3], 6))
    print(
        "signed degrees 0..12, rank four walls",
        *[
            a + b
            for a, b in zip(
                coefficients([2, 4, 6], 12), coefficients([2, 2, 4], 12), strict=True
            )
        ],
    )


def cost():
    for theta, dots, h, order in [(2, 2, 5, 33), (4, 0, 3, 65)]:
        a = 1 + theta
        P = 2 * theta + 2 * dots
        assert a * (P + len(range(h + 1, P + 1))) == order
        for n in range(a):
            for k in (0, 1, 102, 204, 205, 330):
                u = dots + n
                b = theta - n
                length = 7 + k - n
                degree = 3 * b + 2 * u + k
                assert length - (b + k) == h and 2 * b + 2 * u == 8
                assert 2 * degree + 2 * u == 24 + 2 * k and degree - length == 8 - h
                assert (2 * (b + u) - (degree - length)) == h
        print("cost", P, "h", h, "truncation", a, "cone exponent", order)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    cost()
    for fam in ("A", "B", "C"):
        for size in (4, 6, 8) if fam == "A" else (3, 5, 6):
            triple(fam, size)
        for size in (3, 4, 6) if fam == "A" else (2, 4, 5):
            walls(fam, size)
    hilbert()
