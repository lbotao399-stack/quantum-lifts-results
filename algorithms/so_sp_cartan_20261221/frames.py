"""Independent integrations in defining frames. No characteristic polynomial."""

from collections import Counter
from fractions import Fraction as Q
from math import comb, factorial, prod
from functools import cache

from flint import fmpz_mpoly_ctx


def radial(d, k):
    return prod(range(d, d + 2 * k, 2))


def pairs(m):
    return prod(range(1, m, 2))


def real_frame(x, y, a, b):
    d = 2 * len(x) + 1
    # First take columns 1 and 3. Conditional on them, columns 2 and 4
    # are a uniform ordered two-frame in a real space of dimension d-2.
    c = Counter()
    for power in range(b // 2 + 1):
        scale = Q(
            (-1) ** power * comb(b // 2, power) * pairs(b),
            radial(d - 3, b // 2) * radial(d - 2, a // 2 + power),
        )
        for k in range(0, min(a, 2 * power) + 1, 2):
            w = (
                comb(a, k)
                * comb(2 * power, k)
                * factorial(k)
                * pairs(a - k)
                * pairs(2 * power - k)
            )
            u, v = (a - k) // 2, (b - k) // 2
            for i in range(u + 1):
                for j in range(v + 1):
                    c[u - i, v - j, k, 2 * i, 2 * j] += (
                        scale * w * comb(u, i) * comb(v, j) * (-1) ** (i + j)
                    )

    # Gaussian contractions of the remaining columns, with the second
    # column shifted by z times the first. Each row plane contributes
    # the inverse determinant of its four real Gaussian variables.
    @cache
    def coefficient(h, p, q, t, i, j, z):
        if min(p, q, t, i, j, z) < 0:
            return 0
        if not h:
            return int(p + q + t + i + j + z == 0)
        X, Y = x[h - 1], y[h - 1]

        def f(P=0, R=0, T=0, left=0, J=0, Z=0):
            return coefficient(h, p - P, q - R, t - T, i - left, j - J, z - Z)

        return (
            coefficient(h - 1, p, q, t, i, j, z)
            + 2 * X**2 * f(P=1)
            + 2 * Y**2 * (f(R=1) + f(R=1, Z=2))
            + 2 * X * Y * f(T=1, Z=1)
            + X**2 * Y**2 * (f(T=2) - 4 * f(P=1, R=1))
            + X**2 * f(left=2)
            + 2 * X * Y * f(left=1, J=1)
            + Y**2 * f(J=2)
        )

    total = Q(0)
    for (p, q, t, i, j), w in c.items():
        if not w:
            continue
        h, power = p + (t + i + j) // 2, q + (t + i + j) // 2
        num = prod(factorial(s) for s in (p, q, t, i, j))
        for k in range(power + 1):
            total += w * Q(
                (-1) ** k
                * pairs(2 * k)
                * num
                * coefficient(len(x), p, q, t, i, j, 2 * k),
                radial(d, h + k) * radial(d - 1, power),
            )
    coefficient.cache_clear()
    return total


def complex_frame(x, y, a, b):
    # The orthogonal complement to v and J conjugate(v) has complex
    # dimension d-2. Expand cyclic traces of the projected diagonal.
    d = 2 * len(x)
    ctx = fmpz_mpoly_ctx.get(tuple("z" + str(j) for j in range(2 * d)))
    z = ctx.gens()
    h = [v for w in y for v in (w, -w)]
    seen = [v for w in x for v in (w, -w)]
    u = [z[:d], [(-1) ** i * z[d + (i ^ 1)] for i in range(d)]]
    bar = [z[d:], [(-1) ** i * z[i ^ 1] for i in range(d)]]
    B = {
        k: [
            [sum(bar[i][p] * u[j][p] * h[p] ** k for p in range(d)) for j in range(2)]
            for i in range(2)
        ]
        for k in range(1, b + 1)
    }

    def trace(k):
        if k % 2:
            return ctx.constant(0)
        val = ctx.constant(sum(e**k for e in h))
        for mask in range(1, 1 << k):
            pts = [i for i in range(k) if (mask >> i) & 1]
            steps = [j - i for i, j in zip(pts, pts[1:] + [pts[0] + k])]
            mat = B[steps[0]]
            for step in steps[1:]:
                mat = [
                    [sum(mat[i][p] * B[step][p][j] for p in range(2)) for j in range(2)]
                    for i in range(2)
                ]
            val += (-1) ** len(steps) * (mat[0][0] + mat[1][1])
        return val

    tr = {k: trace(k) for k in range(2, b + 1, 2)}
    cycle = [ctx.constant(1)]
    for k in range(2, b + 1, 2):
        t = sum(
            factorial(k - 1) // factorial(k - j) * tr[j] * cycle[(k - j) // 2]
            for j in range(2, k + 1, 2)
        )
        cycle.append(t)

    # Phases of the first column are independent. Keep diagonal terms
    # before multiplying by the first insertion, then use Dirichlet moments.
    ctx2 = fmpz_mpoly_ctx.get(tuple("w" + str(j) for j in range(d)))
    squares = ctx2.from_dict(
        {m[:d]: v for m, v in cycle[-1].to_dict().items() if m[:d] == m[d:]}
    )
    t = squares * sum(v * w for v, w in zip(ctx2.gens(), seen)) ** a
    groups = Counter()
    for m, v in t.to_dict().items():
        groups[sum(m)] += int(v) * prod(factorial(i) for i in m)
    ans = sum(Q(v, prod(range(d, d + k))) for k, v in groups.items())
    return ans / prod(range(d - 2, d - 2 + b))


if __name__ == "__main__":
    from conditional import PROBES

    for x, y, a, b in PROBES:
        print(
            len(x), a, b, real_frame(x, y, a, b), complex_frame(x, y, a, b), flush=True
        )
