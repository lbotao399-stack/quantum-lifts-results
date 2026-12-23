"""Exact controls from split universal complexes. No numerical rank tolerances."""

from itertools import combinations, permutations, product
from pathlib import Path
from hashlib import sha256
from random import Random
from collections import Counter
import sys
from flint import fmpz_poly as Poly
from division import orders

h = Poly([0, 1])
rng = Random(20261223)


def zeros(m, n):
    return [[Poly([]) for _ in range(n)] for _ in range(m)]


def jet(a):
    return [[[int(z[k]) for z in row] for row in a] for k in range(3)]


def transform(a, n):
    # Unimodular shear operations on the frames, including order 1 and 2.
    a = [row[:] for row in a]
    for _ in range(n):
        if len(a) > 1:
            i, j = rng.sample(range(len(a)), 2)
            f = Poly([rng.randrange(-2, 3) for _ in range(3)])
            a[i] = [v + f * w for v, w in zip(a[i], a[j], strict=True)]
        a = list(map(list, zip(*a, strict=True)))
    assert n % 2 == 0
    return a


def minors(a):
    # Independent direct determinantal ideals on the actual product map.
    ans = []
    for n in range(1, 1 + min(len(a), len(a[0]))):
        best = None
        terms = [
            (p, (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :]))
            for p in permutations(range(n))
        ]
        for r in combinations(range(len(a)), n):
            for c in combinations(range(len(a[0])), n):
                det = Poly([])
                for p, sgn in terms:
                    z = Poly([sgn])
                    for i, j in enumerate(p):
                        z *= a[r[i]][c[j]]
                    det += z
                if det:
                    order = next(i for i in range(det.degree() + 1) if det[i])
                    best = order if best is None else min(best, order)
        if best is None:
            break
        ans.append(best - sum(ans))
    assert ans == sorted(ans)
    return ans.count(1), ans.count(2)


def compare(a, incoming, label):
    # In C the maps are x -> (x,0,Nx), (x,y,z) -> z-Nx-Ay.
    d = len(a)
    k = len(incoming)
    source = zeros(d, k)
    for i, v in enumerate(incoming):
        source[i][i] = h**v
    exact = [source[i] + a[i] for i in range(d)]
    enlarged = [
        row + [h**0 * int(j == i) for j in range(k)] for i, row in enumerate(exact)
    ]
    direct = minors(a[k:])
    ranks, predicted = orders(*jet(enlarged))
    assert predicted == direct, (label, ranks, direct)
    assert orders(*jet(transform(enlarged, 14))) == (ranks, predicted)
    naive = orders(*jet(exact))[1]
    return direct, naive


def controls():
    # Second-column remainders that already lie in an earlier image.
    for a, expected in [
        ([[1, h], [0, 0]], (0, 0)),
        ([[h, h**2], [0, 0]], (1, 0)),
        ([[1, h], [h, 0]], (0, 1)),
        ([[1, h], [h, h**2]], (0, 0)),
        ([[1, h, 0], [0, h, h**2], [0, 0, h**2]], (1, 1)),
    ]:
        q = [[v if isinstance(v, Poly) else Poly([v]) for v in row] for row in a]
        assert compare(q, (), a)[0] == expected
        print("earlier images", orders(*jet(q)))
    p = [[h], [Poly([])]]
    assert compare(p, (), 0) == ((1, 0), (1, 0))
    assert compare(p, (3,), 3) == ((0, 0), (1, 0))
    print("incoming zero", (1, 0), "incoming order three", (0, 0))
    p = [[Poly([])], [h**2]]
    assert compare(p, (1,), 1) == ((0, 1), (1, 1))
    print("unmarked state torsion removes the false simple zero")
    seen = Counter()
    for exponents in product(range(5), repeat=3):
        m = zeros(3, 3)
        for i, e in enumerate(exponents):
            if e < 4:
                m[i][i] = h**e
        a = transform(m, 8)
        for incoming in [(), (0,), (1,), (2,), (3,), (1, 3)]:
            direct, naive = compare(a, incoming, (exponents, incoming))
            seen["direct"] += 1
            seen["naive failed"] += int(direct != naive)
            seen["with both"] += int(all(direct))
    assert seen["direct"] == 750 and min(seen["naive failed"], seen["with both"]) > 0
    print("three columns", dict(seen))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise RuntimeError("run with assertions and no arguments")
    for f in ["division.py", "check.py", "README.md", "REVIEW.md", "TEST.md"]:
        print(sha256(Path(__file__).with_name(f).read_bytes()).hexdigest(), f)
    controls()
