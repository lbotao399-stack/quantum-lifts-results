"""Independent Cartesian integrations for the sphere test."""

from math import factorial, comb
from itertools import combinations
from fractions import Fraction as Q
from functools import lru_cache
from flint import acb, arb
from gaussian import Gaussian, X


def num(x):
    return arb(x.numerator) / x.denominator if isinstance(x, Q) else arb(x)


def dot(x, y):
    return sum(i * j for i, j in zip(x, y, strict=True))


@lru_cache(None)
def system(group, r):
    roots = []
    for j in range(r):
        if group in "BC":
            roots.append(
                tuple(int(i == j) * (2 if group == "C" else 1) for i in range(r))
            )
    for j, k in combinations(range(r), 2):
        for t in (-1,) if group == "A" else (-1, 1):
            roots.append(tuple(int(i == j) + t * int(i == k) for i in range(r)))
    return roots


def marginal(roots, alpha, center, Y):
    """P(z,w)=sum_j z^j P_j(w) in the centered perpendicular Gaussian."""
    r = len(alpha)
    others = [
        tuple(int(i == j) for j in range(r)) for i, t in enumerate(alpha) if t == 0
    ]
    support = [i for i, t in enumerate(alpha) if t]
    if len(support) == 2:
        v = list(alpha)
        v[support[0]] *= -1
        others.append(tuple(v))
    assert len(others) == r - 1
    basis = [alpha] + others
    sigma = [dot(v, v) / (2 * Y) for v in others]
    mu = dot(center, alpha)
    p = {(0,) * r: acb(1)}
    for beta in roots:
        rates = [arb(dot(beta, v)) / dot(v, v) for v in basis]
        t = dot(beta, center) - rates[0] * mu
        q = {}
        for k, a in p.items():
            if not t.is_zero():
                q[k] = q.get(k, 0) + a * t
            for i, x in enumerate(rates):
                if not x.is_zero():
                    j = k[:i] + (k[i] + 1,) + k[i + 1 :]
                    q[j] = q.get(j, 0) + a * x
        p = q
    d = sum(dot(alpha, beta) != 0 for beta in roots)
    # Convert spectator monomials to monic Hermite polynomials.
    for i, var in enumerate(sigma, 1):
        q = {}
        for k, a in p.items():
            for h in range(k[i] // 2 + 1):
                j = k[:i] + (k[i] - 2 * h,) + k[i + 1 :]
                c = comb(k[i], 2 * h) * factorial(2 * h) // (factorial(h) * 2**h)
                q[j] = q.get(j, 0) + a * c * var**h
        p = q
    rows = {}
    for k, a in p.items():
        if not k[0] % 2:
            assert 0 in a
            continue
        rows.setdefault(k[1:], {})[k[0]] = a
    coeff = {}
    for powers, row in rows.items():
        norm = arb(1)
        for power, var in zip(powers, sigma, strict=True):
            norm *= factorial(power) * var**power
        for j, a in row.items():
            for k, b in row.items():
                coeff[j, k] = coeff.get((j, k), 0) + a * b.conjugate() * norm
    return d, coeff


def integral(group, weight, t1, t2, magnetic, steps=()):
    r = len(weight)
    roots = system(group, r)
    Y = arb.pi() * t2 * (4 if group == "C" else 2)
    v = [num(x) for x in weight]
    if magnetic:
        center = [a * acb(-t1 / t2, 1) / 2 for a in v]
        scale = (Y * (1 + (t1 / t2) ** 2) * dot(v, v) / 4).exp()
    else:
        center = [acb(arb.pi() * a / Y) for a in v]
        scale = (arb.pi() ** 2 * dot(v, v) / Y).exp()
    bare = None
    parts = [arb(0)] * 4
    for original in roots:
        alpha = original if dot(original, weight) >= 0 else tuple(-i for i in original)
        n = int(dot(alpha, weight)) if magnetic else 0
        if magnetic:
            assert n == dot(alpha, weight)
        b = sum(int(abs(dot(alpha, x))) for x in steps) if steps and magnetic else n
        proj = dot(alpha, alpha)
        d, coeff = marginal(roots, alpha, center, Y)
        g = Gaussian(Y / proj, d)
        phase = (acb(-2, 2 * t1 / t2) * Y / proj).exp()
        mu = dot(alpha, center).real if dot(alpha, weight) else arb(0)
        z = X + acb(mu, arb(n) / 2)
        zbar = X + acb(mu, -arb(n) / 2)
        p = sum(a * z**j * zbar**k for (j, k), a in coeff.items())
        vals = g.moment(p)
        if bare is None:
            bare = vals.real
        assert 0 in vals.imag and 0 in (bare - vals.real)
        pole, eq = g.axis(p, mu, n, b)
        instanton = g.inst(coeff, mu, n, phase)
        if n == 3:
            # Equation (9) in units of the displaced Gaussian.
            mean = sum(
                a * (-1) ** ((k - 1) // 2) for (j, k), a in coeff.items() if j == 1
            )
            beta = acb(1, t1 / t2) * (Y / proj) / 2
            ratio = (-9 * Y / proj * (1 + (t1 / t2) ** 2) / 4).exp()
            parts[3] -= (
                8 * (arb.pi() * Y / proj).sqrt() * ratio * (beta.exp() * mean).real
            )
        assert 0 in pole.imag and 0 in eq.imag
        for idx, term in enumerate([pole.real, eq.real, instanton]):
            parts[idx] += term
    return [scale * x for x in [bare, *parts]]


def orbit(group, weights, tx, ty, mag):
    r = len(weights[0][1])
    vacuum = integral(group, (0,) * r, tx, ty, False)
    res = [arb(0)] * 5
    for mult, weight, steps in weights:
        x = integral(group, weight, tx, ty, mag, steps)
        for k, y in enumerate(x):
            res[k] += mult * y
    return res[0] / vacuum[0], [
        res[k] / res[0] - vacuum[k] / vacuum[0] for k in range(1, 5)
    ]


def h(i, r=3):
    return tuple(Q(int(j == i)) - Q(1, r) for j in range(r))


def path(*steps):
    return tuple(map(sum, zip(*steps, strict=True))), steps


def cubes(n):
    from itertools import combinations_with_replacement
    from collections import Counter
    from math import prod

    ans = []
    for indices in combinations_with_replacement(range(3), n):
        c = Counter(indices)
        if c[0] < c[1] or c[1] < c[2]:
            continue
        mult = factorial(n) // prod(factorial(k) for k in c.values())
        mult *= 6 // prod(
            factorial(k) for k in Counter(c[i] for i in range(3)).values()
        )
        ans.append((mult, *path(*(h(i) for i in indices))))
    assert sum(t[0] for t in ans) == 3**n
    return ans
