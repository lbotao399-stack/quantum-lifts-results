"""Root expression at arbitrary charge, plus independent one-variable Sp contours."""

from fractions import Fraction as Q
from math import prod
from diagrams import pairs, prediction
from marginal import system, dot


def simple_values(g, u):
    a = [x - y for x, y in zip(u[:-1], u[1:], strict=True)]
    if g in "BC":
        a.append((1 + (g == "C")) * u[-1])
    if g == "D":
        a.append(u[-1] + u[-2])
    return tuple(a)


def root_sums(g, simple, top):
    form, groups = system(g, len(simple))
    roots = [v for h in groups.values() for v in h]
    value = {v: dot(v, simple) for v in roots}
    result = {k: Q() for k in range(1, top + 1)}
    for length, orbit in groups.items():
        ratio = max(groups) // length
        for alpha in orbit:
            row = [dot(x, alpha) for x in form]
            for sign in [1, -1]:
                v = sign * value[alpha]
                data = [
                    Q(2 * sign * dot(beta, row), length * value[beta])
                    for beta in roots
                    if beta != alpha and dot(beta, row)
                ]
                for n in range(1, top // ratio + 1):
                    for p, q in pairs(n):
                        h, d = p + q, q - p
                        w, wp = Q(1), Q()
                        for a in data:
                            wp, w = wp * (1 + p * a) + w * a, w * (1 + p * a)
                        result[n * ratio] += (
                            (8 * n * w / h**2 - 2 * d * p * wp / h) / (v + h)
                            - 2 * d * d * w / (h * (v + h) ** 2)
                        ) / (1 + (p == q))
    return result


def sp(u):
    roots = [s * x for x in u for s in [1, -1]]

    def P(x):
        return prod(x - a for a in roots)

    def L(x):
        return sum(1 / (x - a) for a in roots)

    def fixed():
        x = Q(1, 2)
        return (
            P(x) ** 2
            / (P(x - 1) * P(x + 1))
            * (Q(3, 8) + Q(1, 16) * (2 * L(x) - L(x - 1) - L(x + 1)))
        )

    def moving(a):
        x = 1 + a
        return (
            16
            * x**4
            / (4 * x * x - 1) ** 2
            * P(x) ** 2
            / (prod(a - b for b in roots if b != a) * P(x + 1))
        )

    return {
        1: -P(0) / P(1),
        2: -2 * (fixed() + sum(moving(a) for a in roots)),
        3: -Q(2, 3) * P(1) / P(2) * (2 + 2 * L(1) - L(2)),
    }


def check():
    for r in range(2, 11):
        for j in range(1, 4):
            u = [Q(3 * i**j + 11, 4099) for i in range(1, r + 1)]
            a = sp(u)
            b = root_sums("C", simple_values("C", u), 3)
            c = [a[k] - b[k] for k in range(1, 4)]
            assert c == [-1, -2 * r - Q(3, 4), Q(-4, 3)], (r, j, c)
            if r >= 3:
                t = root_sums("A", simple_values("A", u), 8)
                for k in t:
                    base = sum(prediction(u, p, q) for p, q in pairs(k))
                    assert t[k] == base + 2 * r * sum(
                        Q(1, divisor) for divisor in range(1, k + 1) if k % divisor == 0
                    )
        print("USp", 2 * r, "independent contours minus root, charges 1 2 3", *c)
    print("SU(3) to SU(10), charges through 8, 3 rational points per rank")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    check()
