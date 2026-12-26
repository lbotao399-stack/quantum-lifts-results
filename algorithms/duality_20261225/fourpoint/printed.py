"""Compare the whole printed erfc functions by a finite polynomial calculation."""

from fractions import Fraction as Q
from functools import cache
from math import factorial

from classical import G2
from marginal import marginal, weak, moment, kernel, multiply


# Key (e,b) represents y^e [sqrt(pi y) exp(4y) erfc(2 sqrt(y))]^b
def add(*parts):
    f = {}
    for a, p in parts:
        for j, c in p.items():
            f[j] = f.get(j, 0) + a * c
    return {j: c for j, c in f.items() if c}


def shift(p, n):
    return {(e + n, b): c for (e, b), c in p.items()}


def derivative(p):
    f = []
    for (e, b), c in p.items():
        f.append((e * c, {(e - 1, b): 1}))
        if b:
            f.append((c, {(e - 1, 1): Q(1, 2), (e, 1): 4, (e, 0): -2}))
    return add(*f)


@cache
def M(j):
    if not j:
        return {(0, 1): Q(1)}
    if j == 1:
        return {(1, 0): Q(2), (1, 1): Q(-4)}
    return shift(add((2 * (j - 1), M(j - 2)), (-4, M(j - 1))), 1)


def charge(w):
    f = add(
        *[
            (4 * h / (4**k * factorial(k)), shift(M(2 * k + 1), -k))
            for k, h in enumerate(w)
        ]
    )
    v = derivative(f)
    return shift(add((Q(1, 4), derivative(v)), (-1, v)), 2)


def asymptotic(p, n):
    f = []
    for (e, b), c in p.items():
        if not b:
            f.append((c, {e: 1}))
        else:
            f.extend((c * moment(i) / (-4) ** i / 2, {e - i: 1}) for i in range(e + n))
    v = add(*f)
    assert max(v) <= 0
    return [v.get(-j, 0) for j in range(n)]


def printed(norm, u, v):
    return add(
        (norm, {(j + 2, 0): Q(c) for j, c in enumerate(u)}),
        (norm, {(j + 1, 1): Q(c) for j, c in enumerate(v)}),
    )


def main():
    for i in range(1, 12):
        for j in range(1, 12):
            g, h = G2(Q(i, 101), Q(j, 103))
            assert g == -h
    print("G2: (2.60) = (2.52) by 11 x 11 rational interpolation")
    tests = [
        (
            "E",
            6,
            Q(-13, 216466351718400),
            [
                12157131999069225,
                18934598296463850,
                9483953753164905,
                2203639597269720,
                274167552296250,
                19598615078220,
                832047379170,
                21069931512,
                308720493,
                2386970,
                7429,
            ],
            [
                3428445324655575,
                22782924235560825,
                25748332503460875,
                11286279339248025,
                2445570512724150,
                292291551180090,
                20391438408390,
                852523189650,
                21373952355,
                311092605,
                2394399,
                7429,
            ],
        ),
        ("G", 2, Q(21, 128), [175, 62, 3], [81, 231, 65, 3]),
        (
            "F",
            4,
            Q(13, 55050240),
            [1026765495, 1354678605, 494651997, 73337163, 5110965, 176175, 2863, 17],
            [
                294440265,
                1850189040,
                1742611500,
                559329120,
                78123150,
                5281584,
                179004,
                2880,
                17,
            ],
        ),
        ("C", 2, Q(20), [5, 8], [3, 48, 64]),
        ("B", 3, Q(21, 32), [707, 2824, 2496, 512], [317, 7936, 24960, 20480, 4096]),
        (
            "D",
            4,
            Q(7, 1024),
            [136173, 630336, 805632, 358400, 45056],
            [60435, 1567800, 5765760, 6792192, 2912256, 360448],
        ),
        ("C", 3, Q(7), [33, 112, 64], [15, 360, 960, 512]),
        ("C", 4, Q(3, 2), [279, 1480, 1728, 512], [105, 3360, 13440, 14336, 4096]),
    ]
    for g, r, n, u, v in tests:
        a = marginal(g, r, (1,) * r)
        w = a[max(a)]
        c = charge(w)
        assert asymptotic(c, 6) == weak(w, 6)
        if g in "GFE":
            p = printed(
                n,
                [-4 * 8**j * y for j, y in enumerate(u)],
                [8**j * y for j, y in enumerate(v)],
            )
        else:
            p = printed(n, u, [-Q(y, 4) for y in v])
        k = p[1, 1] / c[1, 1]
        print(
            g + str(r),
            "printed / positive mode",
            k,
            "printed powers 0 to -3",
            *asymptotic(p, 4),
        )
        assert not add((1, p), (-k, c)), add((1, p), (-k, c))
        assert k == (-1 if g in "GF" else (1 if g == "E" else 2))
        if g == "C":
            poly = [0, 3, -(8 * r + 2), 3, 0]
            for _ in range(2 * r - 2):
                poly = multiply(poly, -1, 1)
            assert kernel(w) == [v * Q(r * (2 * r + 1), 2) for v in poly]
        if g == "B":
            assert kernel(w) == [
                21 * z for z in (0, 3, -37, 123, -207, 220, -207, 123, -37, 3, 0)
            ]
        if g == "D":
            assert kernel(w) == [
                126 * z
                for z in (0, 1, -12, 47, -122, 167, -182, 167, -122, 47, -12, 1, 0)
            ]
    assert weak(marginal("E", 6, (1,) * 6)[1], 2) == [
        Q(-1971567, 4194304),
        Q(-2485431, 4194304),
    ]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    main()
