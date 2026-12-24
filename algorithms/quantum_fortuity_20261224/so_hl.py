"""Direct orthogonal Hall-Littlewood integral and independent flavour calculation."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import comb, prod
from flint import fmpz_mat


def vector(n):
    ans = []
    for i in range(n // 2):
        for s in (1, -1):
            ans.append(tuple(s if j == i else 0 for j in range(n // 2)))
    if n % 2:
        ans.append((0,) * (n // 2))
    return ans


def denominator(n):
    # Weyl sum for SO(n), using twice the Weyl vector.
    r = n // 2
    rho = tuple(n - 2 - 2 * i for i in range(r))
    ans = Counter()
    for w in permutations(range(r)):
        parity = (-1) ** sum(i > j for pos, i in enumerate(w) for j in w[pos + 1 :])
        for eps in product((1, -1), repeat=r):
            if not n % 2 and prod(eps) < 0:
                continue
            shift = tuple((eps[i] * rho[w[i]] - rho[i]) // 2 for i in range(r))
            ans[shift] += parity * prod(eps)
    return ans


def gauge(n, cap):
    # Exterior powers of the adjoint and the Weyl denominator. The invariant
    # matter weight coefficient is unchanged by all signed permutations.
    weights = vector(n)
    r = n // 2
    adj = [
        tuple(x + y for x, y in zip(a, b, strict=True))
        for a, b in combinations(weights, 2)
    ]
    assert len(adj) == comb(n, 2)
    data = [Counter() for _ in range(1 + cap // 2)]
    data[0][(0,) * r] = 1
    for v in adj:
        for j in range(len(data) - 1, 0, -1):
            for k, c in data[j - 1].items():
                data[j][tuple(x + y for x, y in zip(k, v, strict=True))] -= c
    den = denominator(n)
    ans = Counter()
    for j, block in enumerate(data):
        for k, c in block.items():
            for w, t in den.items():
                a = tuple(abs(x + y) for x, y in zip(k, w, strict=True))
                if sum(a) <= cap - 2 * j:
                    ans[j, tuple(sorted(a))] += c * t
    return {key: c for key, c in ans.items() if c}


def mul(a, b):
    return [sum(a[k] * b[j - k] for k in range(j + 1)) for j in range(len(a))]


def integral(n, x, terms, cap):
    # x_i are inverse-pair sums of flavour fugacities, so the specialized
    # coefficient of every symmetric power is an integer.
    unit = [1] + cap * [0]
    h = unit
    for z in x:
        u = [1, z]
        for j in range(2, cap + 1):
            u.append(z * u[-1] - u[-2])
        h = mul(h, u)

    @cache
    def matter(a):
        if not a:
            return h if n % 2 else unit
        b = a[-1]
        c = [0] * (cap + 1)
        for i in range((cap - b) // 2 + 1):
            c[2 * i + b] = h[i + b] * h[i]
        return mul(c, matter(a[:-1]))

    values = [0] * (cap + 1)
    for (j, k), c in terms.items():
        for i, u in enumerate(matter(k)[: cap + 1 - 2 * j]):
            values[i + 2 * j] += u * c
    return values


def character(t, x):
    # Weyl dimension at the identity and the symplectic alternant elsewhere.
    m = len(x)
    r = list(range(m, 0, -1))
    w = [z + b for z, b in zip(t, r, strict=True)]
    if all(z == 2 for z in x):
        v = prod(Fraction(y, a) for y, a in zip(w, r))
        for i, j in combinations(range(m), 2):
            v *= Fraction(w[i] ** 2 - w[j] ** 2, r[i] ** 2 - r[j] ** 2)
        assert v.denominator == 1
        return v.numerator

    def det(d):
        rows = []
        for z in x:
            values = [0, 1]
            for j in range(2, max(d) + 1):
                values.append(z * values[-1] - values[-2])
            rows.append([values[i] for i in d])
        return int(fmpz_mat(rows).det())

    a, b = det(w), det(r)
    assert b and a % b == 0
    return a // b


def partitions(m, maxsum, bound):
    if not m:
        yield ()
        return
    for i in range(min(maxsum, bound) + 1):
        for t in partitions(m - 1, maxsum - i, i):
            yield (i,) + t


def modules(x, cap):
    m = len(x)
    out = [[0] * (cap + 1) for i in range(2)]
    for v in partitions(m, cap // 2, cap // 2):
        for odd in range(2):
            t = tuple(2 * i + odd for i in v)
            weight = sum(t) + 2 * odd
            if weight <= cap:
                out[odd][weight] += character(t, x)
    return out


def check(n, cap):
    m = n - 2
    assert 2 * m * n - (n * m + m * (m + 1) // 2) == comb(n, 2) - 1
    assert (m + Fraction(3, 2)) - Fraction(m + 1, 2) == Fraction(n, 2)
    a = gauge(n, cap)
    for test in range(3):
        x = (
            [2] * m
            if not test
            else [(3 + i) * (-1 if test == 2 and i % 2 else 1) for i in range(m)]
        )
        got = integral(n, x, a, cap)
        even, odd = modules(x, cap)
        assert got == [v - w for v, w in zip(even, odd, strict=True)], (
            n,
            x,
            got,
            even,
            odd,
        )
        if not test:
            assert odd[n] == comb(2 * m, m) - comb(2 * m, m - 2)
            assert not any(odd[:n])
            assert (even[n], odd[n], got[n]) == {
                5: (0, 14, -14),
                6: (7455, 42, 7413),
                7: (0, 132, -132),
                8: (1467531, 429, 1467102),
            }[n]
            if n == 8:
                dims = [
                    character(tuple(2 * z for z in v), x)
                    for v in partitions(6, 4, 4)
                    if sum(v) == 4
                ]
                assert sorted(dims) == [49686, 75582, 247247, 543400, 551616]
                assert sum(dims) == even[8]
                print("degree-eight even dimensions", *dims)
            print(
                "SO",
                n,
                "even",
                *even[::2],
                "odd from",
                n,
                *odd[n::2],
                "signed at",
                n,
                got[n],
                flush=True,
            )
    print("three exact character evaluations through", cap, "OK", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    for n in (5, 6, 7, 8):
        check(n, 12)
