"""Direct (B.1) Laurent coefficients vs the predicted residue for each factor pair."""

from collections import defaultdict
from fractions import Fraction as Q
from math import isqrt, prod
from functools import cache
import sys


def partitions(n, bound):
    if n == 0:
        yield ()
    else:
        for h in range(min(n, bound), 0, -1):
            for rest in partitions(n - h, h):
                yield (h, *rest)


def pairs(k):
    return [(j, k // j) for j in range(1, isqrt(k) + 1) if k % j == 0]


@cache
def profile(Y):
    return tuple(sorted(i + j for i, h in enumerate(Y) for j in range(h)))


@cache
def rows(Y):
    return tuple(sum(h > j for h in Y) for j in range(Y[0])) if Y else ()


@cache
def self_part(Y):
    series = Q(1)
    log = Q()
    pair = Q()
    val = 0
    for i, h in enumerate(Y):
        for j in range(h):
            arm = rows(Y)[j] - i - 1
            leg = h - j - 1
            z = leg - arm
            b = -arm - leg - 1
            # E-1 = z + b*e
            if not z:
                pair += Q(1, b * b)
            for v, power in ((z, 2), (z - 1, -1), (z + 1, -1)):
                if not v:
                    val += power
                series *= Q(v or b) ** power
                if v:
                    log += Q(power * b, v)
    assert val >= 1 and pair
    return val, series, log, pair


def direct(Ys, u):
    active = [i for i, Y in enumerate(Ys) if Y]
    active_parts = [self_part(Ys[i]) for i in active]
    val = sum(p[0] for p in active_parts)
    if val > 2:
        return Q(), Q()
    lead = 2 * prod(p[1] for p in active_parts) * sum(p[3] for p in active_parts)
    slope = sum(p[2] for p in active_parts)
    for i in active:
        for j, T in enumerate(Ys):
            if i == j:
                continue
            x = u[j] - u[i]
            r = rows(T)
            for col, h in enumerate(Ys[i]):
                for row in range(h):
                    arm = (r[row] if row < len(r) else 0) - col - 1
                    leg = h - row - 1
                    z = x + leg - arm
                    lead *= z * z / (z * z - 1)
                    if val == 1:
                        b = -arm - leg - 1
                        slope += b * (2 / z - 1 / (z - 1) - 1 / (z + 1))
    return (lead, lead * slope) if val == 1 else (Q(), lead)


def prediction(u, p, q):
    k, h = p * q, p + q
    out = Q()
    for a in u:
        term = Q(-k, h)
        log = Q(-1, h)
        for b in u:
            if a == b:
                continue
            x = b - a
            term *= (x + p) * (x + q) / (x * (x + h))
            log -= k / ((x + h) * (x + p) * (x + q))
        out += term * Q(
            4 * (p * p + q * q) + 2 * h * (p - q) ** 2 * log, k * k * (1 + (p == q))
        )
    return out


def test(u, top):
    N = len(u)
    one = defaultdict(list)
    total = 0
    for k in range(1, top + 1):
        shape = {profile((q,) * p): (p, q) for p, q in pairs(k)}
        double = 0
        ns = 0
        cancel = 0
        count = 0
        cols = defaultdict(Q)
        for Y in partitions(k, k):
            v = self_part(Y)[0]
            if v == 1:
                one[k].append(Y)
            ns += 1
            if v > 2:
                continue
            count += 1
            group = shape.get(profile(Y))
            if group is None:
                cancel += 1
            for i in range(N):
                a = [()] * N
                a[i] = Y
                pole, c = direct(a, u)
                cols[group] += c
                double += pole
        assert double == 0 and not cols[None], (k, double, cols[None])
        for p, q in pairs(k):
            pred = prediction(u, p, q)
            assert pred == cols[p, q], (k, p, q, pred, cols[p, q])
        # Two occupied colours can only contribute via valuation one in each.
        both = 0
        for i in range(N):
            for j in range(i):
                for size in range(1, k):
                    for Y in one[size]:
                        for T in one[k - size]:
                            both += 1
                            a = [()] * N
                            a[i], a[j] = Y, T
                            pole, c = direct(a, u)
                            assert not pole
                            cols[None] += c
        assert not cols[None], (k, cols[None])
        total += len(shape)
        print(N, k, ns, count, cancel, both, len(shape), total)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    print("N k partitions active nonrectangle pairs-tested rectangles cumulative")
    u = [Q(1, 17), Q(4, 17), Q(13, 17), Q(21, 19), Q(38, 21)]
    if len(sys.argv) > 1:
        test(u[: int(sys.argv[1])], int(sys.argv[2]))
    else:
        test(u[:3], 36)
        test(u[:4], 24)
        test(u, 18)
