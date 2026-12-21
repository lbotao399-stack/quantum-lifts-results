"""Mixed Haar moments by conditioning on one real plane or quaternionic line."""

from collections import Counter
from fractions import Fraction
from math import comb, factorial, prod


PROBES = (
    ((1, 2, -1), (2, -1, 3), 4, 4),
    ((1, 2, -1, 3), (2, -1, 3, 1), 6, 4),
    ((1, 2, -1, 3, 2), (2, -1, 3, 1, -2), 6, 6),
)


def rising(n, m):
    return prod(range(n, n + m))


def angular(x, y, a, b, group):
    """Return the joint moment, with integer exponents a and b, in trace coordinates."""
    n = len(x)
    assert len(y) == n >= 2 and min(a, b) >= 0 and group in ("B", "C")
    if a % 2 or b % 2:
        return Fraction(0)
    # Coefficient order t,s,u,w,r. The squared transverse argument is 4r.
    pol = Counter({(0, 0, 0, 0, 0): 1})
    if group == "B":
        for i in range(b + 1):
            for k in range((b - i) // 2 + 1):
                pol[0, 0, i, 0, k] = comb(2 * k, k) * comb(2 * k + i, i)

    def times(f, h):
        out = Counter()
        for (i, j, u, w, r), c in f.items():
            if not c:
                continue
            for (ii, jj, uu, ww, rr), v in h.items():
                if i + ii > a or j + jj > b or u + uu + w + ww + 2 * (r + rr) > b:
                    continue
                out[i + ii, j + jj, u + uu, w + ww, r + rr] += c * v
        return out

    for X, Y in zip(x, y):
        # Include one inverse determinant of the complete ambient matrix here.
        pol = times(pol, {(0, 0, 0, 0, 0): 1, (0, 2, 0, 0, 0): -(Y**2)})
        q = {
            (0, 2, 0, 0, 0): 2 * Y**2,
            (0, 4, 0, 0, 0): -(Y**4),
            (0, 0, 1, 0, 0): 2,
            (0, 2, 1, 0, 0): -2 * Y**2,
            (0, 0, 2, 0, 0): -1,
            (2, 0, 0, 0, 0): X**2,
            (2, 2, 0, 0, 0): -2 * X**2 * Y**2,
            (2, 4, 0, 0, 0): X**2 * Y**4,
            (1, 1, 0, 1, 0): 2 * X * Y,
            (1, 3, 0, 1, 0): -2 * X * Y**3,
            (0, 2, 0, 2, 0): Y**2,
        }
        if group == "B":
            q[0, 0, 0, 0, 1] = 4
        else:
            q[0, 2, 0, 0, 1] = 4 * Y**2
        nxt = pol.copy()
        while nxt:
            nxt = times(nxt, q)
            pol.update(nxt)

    def weight(k):
        total = 0
        for i in range(k + 1):
            for j in range(k - i + 1):
                h = k - i - j
                factor = comb(k, i) * comb(k - i, j) * (-1) ** (j + h)
                factor *= factorial(2 * i) * factorial(2 * j) * factorial(h) ** 2
                total += factor * pol[a, b, 2 * i, 2 * j, h]
        return Fraction(factorial(a) * total, rising(2 * n, a + 2 * k))

    m = b // 2
    total = sum((-1) ** k * comb(m + 1, k + 1) * weight(k) for k in range(m + 1))
    return total * Fraction(factorial(b), rising(2 * n - 2, b))


if __name__ == "__main__":
    for x, y, a, b in PROBES:
        print(len(x), a, b, *(angular(x, y, a, b, g) for g in "BC"))
