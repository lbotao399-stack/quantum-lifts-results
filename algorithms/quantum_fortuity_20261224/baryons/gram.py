"""Project determinant primaries away from every extending meson, over the rationals."""

from collections import Counter
from functools import cache
from itertools import permutations, product
from math import comb, factorial, prod

from flint import fmpq, fmpq_mat
from projection import lowered, mode_orders


@cache
def parts(k, n):
    """Partitions of k padded with zeros to exactly n entries."""
    if n == 1:
        return ((k,),)
    return tuple(
        (i,) + x
        for i in range(k, k // n - 1, -1)
        for x in parts(k - i, n - 1)
        if i >= x[0]
    )


def orbit(x):
    return factorial(len(x)) // prod(factorial(m) for m in Counter(x).values())


def weight(p, n):
    """One N per cycle and the permutation sign from the two volume forms."""
    rest = set(range(len(p)))
    a = 1
    while rest:
        i = rest.pop()
        a *= n
        while p[i] in rest:
            i = p[i]
            rest.remove(i)
            a *= -1
    return a


@cache
def shifts(n, b):
    count = Counter()
    for p in permutations(range(n)):
        count[tuple(b[i] for i in p)] += weight(p, n)
    return tuple(count.items())


def primary(n, k):
    return [
        (-1) ** (k - i)
        * fmpq(
            factorial(n + k - 1) * factorial(n - 1),
            factorial(n + i - 1) * factorial(n + k - i - 1),
        )
        for i in range(k + 1)
    ]


def matrices(n, k):
    """Colour contractions, split-versus-meson coefficients, then split norms."""
    w = parts(k, n)
    C = []
    T = []
    for v in w:
        t = [0] * (k + 1)
        g = Counter()
        for a in product(*(range(d + 1) for d in v)):
            b = tuple(i - j for i, j in zip(v, a, strict=True))
            t[sum(a)] += 1
            for u, c in shifts(n, b):
                e = tuple(
                    sorted((i + j for i, j in zip(u, a, strict=True)), reverse=True)
                )
                g[e] += c
        C.append([fmpq(g[z], factorial(n) * orbit(z)) for z in w])
        T.append(t)
    M = fmpq_mat(C)
    assert M == M.transpose()
    G = fmpq_mat(
        [
            [
                comb(n + i - 1, i) * comb(n + k - i - 1, k - i) * int(i == j)
                for i in range(k + 1)
            ]
            for j in range(k + 1)
        ]
    )
    return M, fmpq_mat(T), G


def current_form(n, k):
    """Independently commute actual matrix units. No sum over colour loops."""

    @cache
    def pair(word):
        if not word:
            return 1
        if word[0][0] < 0 or word[-1][0] >= 0:
            return 0
        i = max(j for j, w in enumerate(word) if w[0] >= 0)
        m, a, b = word[i]
        result = 0
        for j in range(i + 1, len(word)):
            r, c, d = word[j]
            if b != c and a != d:
                continue
            pre = word[:i] + word[i + 1 : j]
            end = word[j + 1 :]
            if b == c:
                result += pair(pre + ((m + r, a, d),) + end)
            if a == d:
                result -= pair(pre + ((m + r, c, b),) + end)
            if a == d and b == c and m == -r:
                result -= n * m * pair(pre + end)
        return result

    p = parts(k, n)
    signed = [
        (r, (-1) ** sum(u > v for i, u in enumerate(r) for v in r[i + 1 :]))
        for r in permutations(range(n))
    ]
    M = []
    for placement in p:
        row = []
        # The two flavour frames fix one of the meson terms. Antisymmetrize the dual.
        left = tuple((-1 - v, i, n + i) for i, v in enumerate(placement))
        for mu in p:
            a = set(permutations(mu))
            w = sum(
                s * pair(tuple((u + 1, n + r[i], i) for i, u in enumerate(v)) + left)
                for v in a
                for r, s in signed
            )
            row.append(fmpq((-1) ** n * w, factorial(n) * len(a)))
        M.append(row)
        pair.cache_clear()
    return fmpq_mat(M)


def shifted(n, j, k):
    """Split coefficients for the (k-j)-th divided derivative of X_j."""
    v = primary(n, j)
    return [
        sum(comb(i, t) * comb(k - i, j - t) * v[t] for t in range(j + 1))
        for i in range(k + 1)
    ]


def run():
    checked = 0
    inner = 0
    for n in range(3, 7):
        norms = []
        ratios = []
        for k in range(11):
            C, T, G = matrices(n, k)
            if k <= {3: 10, 4: 6, 5: 3, 6: 0}[n]:
                assert C == current_form(n, k)
                checked += 1
            # Schur complement, keeping all split-pair placements.
            A = C.solve(T)
            S = G - T.transpose() * A
            assert S.rank() == k
            x = fmpq_mat([primary(n, k)])
            overlap = T * x.transpose()
            assert overlap[0, 0] == fmpq((1 + (-1) ** k) * (n - 1), 2 * n + k - 2)
            D = comb(2 * n + 2 * k - 2, k)
            norm = (x * S * x.transpose())[0, 0]
            assert (x * G * x.transpose())[0, 0] == D
            assert (norm == D) == (k % 2 == 1)
            assert (norm > 0) == (k != 0)
            norms.append(norm)
            ratios.append(str(1 - norm / D))
            if k == 2:
                assert list(A * x.transpose()) == [
                    fmpq(n - 1, 2 * (2 * n + 7)) * u for u in [4, -3]
                ]
                assert norm == fmpq(
                    (2 * n + 1) ** 2 * (n * n + 4 * n + 1), n * (2 * n + 7)
                )
            # A second basis includes all previously projected primaries and translations.
            V = fmpq_mat([shifted(n, j, k) for j in range(k + 1)])
            B = V * S * V.transpose()
            for j in range(k + 1):
                for t in range(k + 1):
                    assert (
                        B[j, t]
                        == int(j == t) * comb(2 * n + j + k - 1, k - j) * norms[j]
                    )
            if k:
                # Compare every negative-mode projection to its positive Ward row.
                for m, orders in enumerate(mode_orders(k), 1):
                    r = fmpq_mat([lowered(n, k, orders)])
                    c = r * V.transpose()
                    assert all(
                        not c[0, j] for j in range(k + 1) if j < m or (j - m) % 2
                    )
                    coeff = [fmpq(0)] + [c[0, j] / B[j, j] for j in range(1, k + 1)]
                    assert fmpq_mat([coeff]) * V * S == r
                    if m == k:
                        assert coeff[-1] == fmpq(n**k * D, comb(n + k - 1, k)) / norm
                    inner += 1
        print("Colours", n, "fraction removed at orders 1 through 6", ratios[1:7])
        shifts.cache_clear()
    print("Two current Gram constructions agree in", checked, "cases.")
    print("All", inner, "mode projections agree in the two bases.")


if __name__ == "__main__":
    run()
