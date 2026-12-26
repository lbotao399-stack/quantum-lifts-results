"""Physical charge representatives and an independent cubic residual integral."""

from fractions import Fraction as Q
from math import comb
from flint import acb, arb, ctx
from sphere import orbit, cubes, path, h, num
from gaussian import X


def three(y, ratio):
    """Bare expectation and missing response, in vacuum units."""
    Y = y * (1 + ratio**2)
    bare = (
        3 * (3 * Y).exp() * (1 + 9 * Y + 27 * Y**2 / 2)
        + 18 * Y.exp() * (1 + 3 * Y + 3 * Y**2 / 2 + Y**3 / 3)
        + 6
    )
    a = X + acb(-ratio, 1) / 4
    b = X + acb(-ratio, -1) / 4
    p = 9 * a**2 * (9 * b**2 + arb(1) / 4)
    mean = p[0] + p[2] / (24 * y) + p[4] * 3 / (24 * y) ** 2
    plus = acb(y, y * ratio) / 2
    corr = (
        -256
        * arb.pi().sqrt()
        * y**3
        * y.sqrt()
        * (3 * Y / 4).exp()
        * (plus.exp() * mean).real
    )
    if ratio == 0:
        simple = (
            -arb.pi().sqrt()
            * y.sqrt() ** 3
            * (5 * y / 4).exp()
            * (45 * y * y + 132 * y + 108)
        )
        assert 0 in corr - simple
    return bare, corr


def spin_cube():
    from collections import Counter
    from itertools import product

    # Use independent row signs, permutations of coordinates, and permutations of factors.
    counts = Counter()
    for seq in product(range(4), repeat=4):
        x = Counter(seq)
        counts[(x[0], *sorted((x[j] for j in range(1, 4)), reverse=True))] += 16
    assert sum(counts.values()) == 4096
    for row, mult in sorted(counts.items()):
        seq = [j for j, t in enumerate(row) for _ in range(t)]
        steps = [tuple(Q(-1 if ell == j else 1, 2) for j in seq) for ell in (1, 2, 3)]
        yield (mult, *path(*steps))


def cases():
    for n in range(1, 4):
        yield "A", f"three-{n}", cubes(n)
    yield (
        "A",
        "three-conjugate",
        [
            (6, *path(h(0), tuple(-x for x in h(1)))),
            (3, *path(h(0), tuple(-x for x in h(0)))),
        ],
    )
    a = Q(1, 2)
    yield "A", "four-exterior", [(6, (a, a, -a, -a), ())]
    u = (1, 0, 0, 0)
    v = (0, 1, 0, 0)
    w = (a,) * 4
    yield "D", "vector", [(8, u, ())]
    yield "D", "spin", [(8, w, ())]
    yield "B", "vector", [(8, u, ())]
    yield "C", "spin", [(16, w, ())]
    yield (
        "B",
        "vector-pair",
        [(8, *path(u, u)), (48, *path(u, v)), (8, *path(u, (-1, 0, 0, 0)))],
    )
    yield (
        "C",
        "spin-pair",
        [(16 * comb(4, k), *path(w, (a,) * k + (-a,) * (4 - k))) for k in range(5)],
    )

    neg = tuple(-i for i in v)
    yield (
        "B",
        "vector-cube",
        [
            (8, *path(u, u, u)),
            (144, *path(u, u, v)),
            (192, *path(u, v, (0, 0, 1, 0))),
            (24, *path(v, v, neg)),
            (144, *path(u, v, neg)),
        ],
    )
    yield "C", "spin-cube", list(spin_cube())


def match(label, g, weights, real, imag):
    other = {"B": "C", "C": "B", "A": "A", "D": "D"}[g]
    u = num(real)
    v = num(imag)
    f = 1 / ((2 if g in "BC" else 1) * (u * u + v * v))
    a, p = orbit(g, weights, u, v, True)
    b, q = orbit(other, weights, -u * f, v * f, False)
    assert a > 0 and 0 in a - b and abs(b / a - 1) < arb("1e-55")
    assert q[1] == 0
    assert q.pop() == 0
    correction = p.pop()
    if label == "three-3":
        bare, missing = three(arb.pi() * v, u / v)
        assert 0 in a - bare
        assert 0 in correction - missing / a
        assert correction < arb("-0.01")
    if "cube" in label:
        assert 0 not in correction
    # Compare all sectors only after assembling each independently.
    raw = sum(q) - sum(p)
    defect = raw - correction
    assert 0 in defect and abs(defect) < arb("1e-29"), (g, label, defect)
    assert 0 not in q[2] - p[2]
    print(
        g + "->" + other,
        label,
        *(v.str(14) for v in (sum(q), sum(p), q[2] - p[2], correction)),
        "ok",
    )


if __name__ == "__main__":
    ctx.prec = 336
    for real, imag in [(0, 1), (Q(1, 3), Q(5, 6))]:
        print("tau1 tau2", real, imag)
        print(
            "magnetic->electric line electric midpoint electric-minus-magnetic-pole-instantons correction check"
        )
        for g, label, weights in cases():
            match(label, g, weights, real, imag)
