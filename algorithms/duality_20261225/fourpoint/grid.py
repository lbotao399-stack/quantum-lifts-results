"""Check the rectangular contour by affine chamber fractions before restriction."""

from fractions import Fraction as Q
from itertools import product
from chambers import chamber, clear


def columns(p, q, g, a, b):
    """A moving grid uses g='A' and omits the overall translation and its half."""
    a, b = Q(a), Q(b)
    step = (-1) ** (q - 1) / a**q
    if g == "A":
        return step ** (p - 1) / b ** (q - 1)
    if p % 2:
        middle = (
            b ** (-(q // 2))
            if q % 2
            else (1 if g == "C" else -1) * b ** (1 - q // 2) / 2
        )
        return step ** (p // 2) * middle
    m = (q - 1) // 2
    value = (-1 / (a * b)) ** m
    limit = (1 / b**2) ** m
    if q % 2:
        middle = (value if g == "C" else 0) - limit / 2
    else:
        middle = (((2 if g == "B" else 0) - b / a) * value - limit) / (8 * b)
    return step ** (p // 2 - 1) * middle


def graph(p, q, g, a, b, fixed=True):
    # horizontal step A, opposite -A+a. vertical B, opposite -B+b.
    a, b = Q(a), Q(b)
    half = g in ("B", "D")
    V = list(product(range(p), range(q)))

    def mirror(x):
        return p - 1 - x[0], q - 1 - x[1]

    reps = [x for x in V if (x > mirror(x) if fixed else x != (0, 0))]
    k = len(reps)

    def unit(x):
        return tuple(int(u == x) for u in reps)

    def y(x):
        if not fixed or x >= mirror(x):
            return unit(x)
        return tuple(-u for u in unit(mirror(x)))

    def edge(x, w):
        return tuple(a - b for a, b in zip(y(w), y(x)))

    P = []
    N = []
    sg = 1
    for i, j in V:
        for s, t, h in [(1, 0, a), (0, 1, b)]:
            x = i, j
            w = i + s, j + t
            if w not in V:
                continue
            if fixed and x > mirror(w):
                continue
            if fixed and x == mirror(w):
                r = y(w)
                if half:
                    P.append((tuple(-d for d in r), h / 2))
                    sg *= -1
                else:
                    P.append((r, Q()))
            else:
                r = edge(x, w)
                P.append((r, Q()))
                P.append((tuple(-d for d in r), h))
                sg *= -1
        if i + 1 < p and j + 1 < q:
            x = i, j
            w = i + 1, j + 1
            if fixed and x > mirror(w):
                continue
            if fixed and x == mirror(w):
                if g == "D":
                    N.append((y(w), Q()))
                elif g == "B":
                    N.append((y((i + 1, j)), (b - a) / 2))
                else:
                    N.append((y((i + 1, j)), b / 2))
            else:
                N.append((edge(x, w), Q()))
                N.append((edge((i, j + 1), (i + 1, j)), b))
    assert len(P) - len(N) - k == (k + (p * q % 2) - 1 if fixed else k)
    return tuple(sorted(P)), tuple(sorted(N)), sg, k


def integral(p, q, g, a, b):
    P, N, c, k = graph(p, q, g, a, b, g != "A")
    if not k:
        return Q(1)
    return c * chamber(P, N, k)


def test():
    # Use raw, unshifted variables for the independent chamber integral.
    count = 0
    for area in range(1, 14):
        moving = folded = 0
        for p in range(1, area + 1):
            if area % p:
                continue
            q = area // p
            for g in ("A" if area <= 6 else "") + ("C" if area % 2 else "BCD"):
                for a, b in [(1, 2), (3, 1), (5, 7)]:
                    val = integral(p, q, g, a, b)
                    expected = columns(p, q, g, a, b)
                    assert val == expected, (p, q, g, a, b, val, expected)
                    moving += g == "A"
                    folded += g != "A"
                clear()
        count += moving + folded
        print("area", area, "relative", moving, "reflected", folded)
    print("chamber checks", count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    test()
