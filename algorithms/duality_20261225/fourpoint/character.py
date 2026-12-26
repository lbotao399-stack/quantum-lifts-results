"""Exact tests for the regularity proof, independent of the grid residues."""

from fractions import Fraction as Q
from itertools import product
from math import prod
from random import Random

from flint import fmpz_mat as Mat


def form(n, skew):
    if not skew:
        return Mat([[int(i == j) for j in range(n)] for i in range(n)])
    assert n % 2 == 0
    return Mat(
        [[int(i ^ 1 == j) * (1 - 2 * (i % 2)) for j in range(n)] for i in range(n)]
    )


def trace(X):
    return sum(X[i, i] for i in range(X.nrows()))


def bracket(X, Y):
    return X * Y - Y * X


def pairing():
    rng = Random(4261)
    tested = 0
    for n, m, skew in [
        (4, 7, True),
        (4, 8, True),
        (4, 6, False),
        (5, 6, False),
        (8, 9, True),
        (9, 8, False),
    ]:
        V, W = form(n, skew), form(m, not skew)

        def random(i, j):
            return Mat([[rng.randrange(-7, 8) for _ in range(j)] for _ in range(i)])

        def adj(A):
            return (1 - 2 * int(skew)) * V * A.transpose() * V

        def star(frame):
            return (2 * int(skew) - 1) * W * frame.transpose() * V

        def field(sign):
            X = random(n, n)
            return X + sign * adj(X)

        for _ in range(8):
            X, Y, Z, T = [field(s) for s in (1, 1, -1, -1)]
            frame = random(n, m)
            D = frame * star(frame)
            assert adj(D) == -D
            a = trace((bracket(X, Y) + D) * bracket(Z, T))
            b = trace(bracket(X, Z) * bracket(Y, T))
            c = trace(bracket(X, T) * bracket(Y, Z))
            d = trace(star(Z * frame) * T * frame)
            assert a - b + c + 2 * d == 0 and d
            tested += 1
    print("quadratic trace pairings", tested)


def jordan():
    # Construct all commutator solutions up to a random centralizer matrix.
    rng = Random(2579)
    heights = [1, 2, 2, 3, 4, 5, 6]
    tested = 0

    def draw():
        return rng.choice((-3, -2, -1, 1, 2, 3))

    for changes in product([0, 1], repeat=max(heights)):
        d = [sum(changes[:length]) for length in heights]
        basis = [(a, r) for a, length in enumerate(heights) for r in range(length)]
        n = len(basis)
        X = Mat([[int(a == b and h == r + 1) for b, r in basis] for a, h in basis])
        col = Mat([[draw() if r >= d[a] else 0] for a, r in basis])
        row = Mat([[draw() if r < d[a] else 0 for a, r in basis]])
        if not any(col.entries()) or not any(row.entries()):
            continue
        images = []
        for b, m in enumerate(heights):
            z = Mat(n, 1)
            # x^m Y(1) = sum_{r<m} x^(m-1-r) i j(x^r)
            right = sum(
                (
                    (X ** (m - 1 - r)) * col * row[0, basis.index((b, r))]
                    for r in range(m)
                ),
                Mat(n, 1),
            )
            for i, (a, h) in enumerate(basis):
                z[i, 0] = (
                    right[basis.index((a, h + m)), 0] if h + m < heights[a] else draw()
                )
            for r in range(m):
                images.append(z.entries())
                z = X * z - col * row[0, basis.index((b, r))]
            assert not any(z.entries())
        Y = Mat(images).transpose()
        assert bracket(X, Y) == col * row
        assert all(
            not Y[i, j]
            for i, (a, h) in enumerate(basis)
            for j, (b, r) in enumerate(basis)
            if h < d[a] and r >= d[b]
        )
        tested += 1
    print("nilpotent commutator solutions", tested, "dimension", n)


def residues(D, N):
    return [
        (
            x,
            prod(x * x - a * a for a in N)
            / (2 * x * prod(x * x - a * a for a in D if a != x)),
        )
        for x in D
    ]


def fourier(F, V):
    pairs = [residues([a for a, j in d], [a for a, j in n]) for d, n in (F, V)]
    (f, v) = [sum(t for x, t in p) for p in pairs]
    ans = f * f + 4 * f * v + v * v / 2
    for a, u in pairs[0]:
        for c, w in pairs[1]:
            b = sum(s / (a + x + c) for x, s in pairs[0])
            d = sum(s / (2 * a + c + x) for x, s in pairs[1])
            ans += 4 * u * w * (2 * b * d - b - d)
    return ans


def torus(F, V):
    """Do two ordinary outer-circle residues, first z1 then z2.
    The Fourier frequencies are sufficiently large in this order, N2 >> N1.
    Only the leading coefficient near the identity is needed.
    """
    rows = []
    for (i, j), (den, num) in [((1, 0), F), ((0, 1), F), ((1, 1), V), ((1, -1), V)]:
        for power, factors in [(-1, den), (1, num)]:
            for a, m in factors:
                for s in (m, -m):
                    rows.append((i * s, j * s, m * a, power))
    M = len(rows) + 1
    count = [0, 0]
    val = Q()
    for r, (i, j, a, power) in enumerate(rows):
        if i <= 0 or power != -1:
            continue
        for phase1 in [1, -1] if i == 2 else [1]:
            # z1 = phase1 exp(beta*a/i) z2^(-j/i)
            for s, (k, length, b, other) in enumerate(rows):
                if s == r or other != -1:
                    continue
                c = b - k * a / i
                t = length - k * j // i
                assert k * j % i == 0 and abs(t) <= 2
                if not t:
                    continue
                # Take the log-radius of z2 infinitesimally positive.
                if c / t <= 0:
                    continue
                for phase2 in [1, -1]:
                    if phase1 ** abs(k) * phase2 ** abs(t) != 1:
                        continue
                    A = phase1 * phase2 ** abs(j // i)
                    y = c / t
                    x = (a - j * y) / i
                    order = 0
                    value = Q(1, i * t)
                    for h, (u, w, d, ex) in enumerate(rows):
                        if h == r or h == s:
                            continue
                        if A ** abs(u) * phase2 ** abs(w) == -1:
                            value *= Q(2) ** ex
                        else:
                            z = d - u * x - w * y
                            assert z or ex == 1
                            if not z:
                                value = Q()
                                break
                            value *= z**ex
                            order += ex
                    minus = (A < 0) + (phase2 < 0)
                    count[bool(minus)] += 1
                    if minus:
                        assert order + 2 * M * minus > 2
                    else:
                        # Unnormalized insertion contributes 4^(2M).
                        assert not value or order == 2
                        val += value
    assert all(count)
    return val, count


def check():
    pairing()
    jordan()
    # A signed two-variable arrangement with independent offsets, winding
    # two at the single anchors and winding one at the two pair arguments.
    # Keep all four pole factors of V and vary the number of colours in F.
    for r in [2, 3, 4, 6]:
        totals = [0, 0]
        for j in range(1, 4):
            V = (
                [(Q(a), 1) for a in (107, 153, 317, 601)],
                [(Q(a), 1) for a in (0, 260, 424, 708)],
            )
            poles = [(Q(a, 2), 2) for a in (191 + j, 523 + 2 * j)]
            nums = [(Q(0), 2), (Q(130), 2)]
            for i in range(1, r + 1):
                for sign in (-1, 1):
                    delta = Q(sign * (7 * i * i + 11), 43)
                    poles.append((130 + delta, 1))
                    nums.append((142 + delta, 1))
            F = (poles, nums)
            val, count = torus(F, V)
            assert val == fourier(F, V), (r, j, val, fourier(F, V))
            totals = [a + b for a, b in zip(totals, count, strict=True)]
        print(
            "colours",
            r,
            "two-circle checks",
            3,
            "identity residues",
            totals[0],
            "other signs",
            totals[1],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    check()
