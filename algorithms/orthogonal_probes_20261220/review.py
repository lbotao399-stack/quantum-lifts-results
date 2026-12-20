"""Independent branching, overlap and control checks. No solver imports."""

from functools import cache
from fractions import Fraction as Q
from itertools import permutations, combinations
from collections import Counter
from pathlib import Path
from math import factorial, prod, comb
import json


@cache
def tableaux(t):
    hooks = prod(
        1 + x - j + sum(y >= j for y in t[i + 1 :])
        for i, x in enumerate(t)
        for j in range(1, x + 1)
    )
    den = factorial(sum(t))
    assert den % hooks == 0
    return den // hooks


def remove(t, rows):
    u = tuple(x - int(i in rows) for i, x in enumerate(t))
    if min(u) >= 0 and tuple(sorted(u, reverse=True)) == u:
        return u


def spectator(t, k):
    # Probability of each pair type via a last-letter branching, rather than
    # using the rectangular content identity.
    n = sum(t)
    scalar = sum(tableaux(w) for r in combinations(range(3), 2) if (w := remove(t, r)))
    pair0 = Q(comb(n, 2) * scalar, tableaux(t))
    first_dot = 3 - k
    content = t[first_dot] + 1 - (first_dot + 1)
    mixed = 0
    check = 0
    for i in range(3):
        w = remove(t, [i])
        if w:
            left = t[i] - i - 1
            mixed += tableaux(w) * (1 - Q(1, content - left))
            check += tableaux(w)
    assert check == tableaux(t)
    pair1 = Q(n * k * mixed, 2 * check)
    pair2 = comb(k, 2)
    return [Q(w, pair0 + pair1 + pair2) for w in (pair0, pair1, pair2)]


def translated(k, Y):
    # Create a divided derivative at each factor and evaluate its Wick norm.
    out = [0, 0, 0]
    for i in range(Y):
        dots = int(i < k - 1)
        out[1 + dots] += Q((1 + dots) ** 2, factorial(1 + dots))
    return [Q(u, sum(out)) for u in out]


def fields(weights):
    # The dot count n gives a spin n/2 representation. Use the trace over
    # the magnetic states to evaluate the right-rotation sum.
    total = [0, 0, 0]
    for n, r in enumerate(weights):
        E = Q(3 + n, 2)
        internal = Q(1 + n, 2)
        casimir = 3 * sum((Q(n, 2) - j) ** 2 for j in range(n + 1)) / (n + 1)
        total[0] += E * r / 4
        total[1] += internal * r / 16
        total[2] += E * casimir * r / 4
    return total


@cache
def spin(t):
    vals = Counter({0: 1})
    for n in t:
        out = Counter()
        for i in range(n + 1):
            for j in range(n - i + 1):
                for m, c in vals.items():
                    out[m + i - j] += c
        vals = out
    return vals[0] - vals[1]


def extra(p, k):
    # First determinant on three scalar labels and k identical plus dots.
    # Each odd occurrence requires a distinct auxiliary weight.
    highest = tuple(p - int(i >= 3 - k) for i in range(3))
    r = 0
    for q in permutations(range(3)):
        w = tuple(x - i + j for i, (x, j) in enumerate(zip(highest, q)))
        dim = 0
        for select in combinations([-1, 0, 1], k):
            z = sum(select)
            dst = Counter({z: 1})
            for n in w:
                poly = Counter(i - j for i in range(n + 1) for j in range(n - i + 1))
                out = Counter()
                for i, a in dst.items():
                    for j, b in poly.items():
                        out[i + j] += a * b
                dst = out
            dim += dst[0] - dst[1]
        r += dim * (-1) ** sum(x > y for i, x in enumerate(q) for y in q[i + 1 :])
    return r


def control(N):
    # A protected trace Tr(lambda_+ phi^1) and its spacetime translation.
    # The two Wick-orthogonal derivatives have relative norms two and one.
    n = N * (N - 1) // 2
    g = 3 * n
    value = [
        Q(2 * n * 5 + n * 4, 8 * g),
        Q(2 * n * 3 + n * 2, 32 * g),
        Q(2 * n * 10 + n * 3, 8 * g),
    ]
    assert fields(translated(2, 2)) == value == [Q(7, 12), Q(1, 12), Q(23, 24)]


def quadratic(p, v, w):
    return sum(v[i] * p[i][j] * w[j] for i in range(3) for j in range(3))


def matrix_test():
    # One real coordinate in each band. The rest of each band can use the
    # same diagonal. Retain off-diagonal entries between all three bands.
    e = [Q(3, 128), Q(31, 64), Q(3, 16)]
    M = [[e[i] if i == j else Q(1, 512) for j in range(3)] for i in range(3)]
    B = [[1, 2, 1], [0, 1, 1], [1, 1, 1]]
    vf = [[0, -1, 1], [1, 0, -1], [-1, 1, 1]]
    for i in range(3):
        for j in range(3):
            assert sum(vf[i][k] * B[k][j] for k in range(3)) == int(i == j)
    assert 2 * Q(1, 512) < Q(1, 128)
    assert Q(9, 32) - Q(1, 32) - Q(2, 128) == Q(15, 64) > Q(1, 5)
    for i, midpoint in enumerate(e):
        radius = sum(abs(q) for j, q in enumerate(M[i]) if i != j)
        assert 0 < midpoint - radius < midpoint + radius < Q(1, 2)
    assert 0 < Q(5, 2048) < e[2] and 1 - 2 * e[2] + Q(5, 2048) > 0
    assert Q(2, 5) * Q(5, 2048) == Q(1, 1024)
    for relative in (Q(1), Q(3, 5)):
        probe = [[relative * x for x in row] for row in M]
        metric = [[int(i == j) for j in range(3)] for i in range(3)]
        for form in (probe, metric):
            changed = [[quadratic(form, u, v) for u in B] for v in B]
            for i in range(3):
                for j in range(3):
                    assert quadratic(changed, vf[i], vf[j]) == form[i][j]
        assert (
            quadratic(probe, [1, 1, 0], [-1, 1, 0])
            == relative * (e[1] - e[0])
            > Q(1, 5)
        )


def verify(row):
    p, k = row["p"], row["k"]
    t = tuple(row["shape"])
    assert extra(p, k) == 1
    w = spectator(t, k)
    z = translated(k, 3 * p - 1)
    assert sum(w) == sum(z) == 1 and min(*w, *z) >= 0
    A = fields(w)
    B = fields(z)
    assert A == list(map(Q, row["rectangular"])) and B == list(
        map(Q, row["translated"])
    )
    scores = [(b - a) * s for a, b, s in zip(A, B, [4, 16, Q(4, 5)])]
    assert min(scores) > Q(1, 5) and scores == list(map(Q, row["contrasts"]))
    delta = Q(row["independence_minor"])
    if k == 1:
        assert not delta
    if k == 2:
        assert delta == Q(4 * (1 - p), 9 * p * p * (p + 1)) < 0
    if k == 3:
        assert delta == Q(-8 * (p - 1), (p + 1) * (3 * p + 1) * (2 * p + 3)) < 0
    tail = 0
    for idx, block in enumerate(row["physical"]):
        assert block["N"] == 3 * p - 1 + 2 * idx
        control(block["N"])
        n = block["multiplicities"][0]
        a = block["rectangle"]
        b = block["parent"]
        assert 0 < a and 0 < b and a + b < n
        assert [v * a / n for v in scores] == list(map(Q, block["weighted"]))
        # Conditional Haar conjugation on traceless symmetric tensors,
        # using the Hilbert-Schmidt norm of the difference of unit ensembles.
        var = Q(n, 4) * (Q(1, a) + Q(1, b)) / (n * (n + 1) // 2 - 1)
        assert 25 * var <= Q(block["conditional_error_bound"])
        tail += 3 * 25 * var
    assert (
        sum(row["physical"][0]["multiplicities"])
        - sum(row["physical"][1]["multiplicities"])
        == 1
    )
    assert [v * (n - a) / (n * (n + 1)) for v in scores] == list(map(Q, row["drop"]))
    print(p, k, "pair", *w, "translation", *z, "contrasts", *scores)
    return tail


if __name__ == "__main__":
    matrix_test()
    out = json.loads(Path("data.json").read_text())
    assert len(out["tests"]) == 9
    stable = {}
    for line in Path("branches.txt").read_text().splitlines():
        p, k, s, a = map(int, line.split())
        stable[p, k, s] = a
    assert len(stable) == 135
    lookup = {}
    for line in Path("selection.txt").read_text().splitlines():
        p, k, m, raw, earlier, t, f = map(int, line.split())
        lookup[p, k] = (m, raw - earlier, t)
    winners = [
        p
        for p in range(9, 26, 2)
        if all(
            lookup[p, k][0] >= 300000 and min(lookup[p, k][1:]) > 0 for k in (1, 2, 3)
        )
    ][:3]
    assert sorted((r["p"], r["k"]) for r in out["tests"]) == [
        (p, k) for p in winners for k in (1, 2, 3)
    ]
    for r in out["tests"]:
        p, k = r["p"], r["k"]
        m, h, t = lookup[p, k]
        assert r["j"] == 6 * p + k
        assert r["shape"] == [p] * (3 - k) + [p - 1] * k
        assert r["compact_dimension"] == (k + 1) * comb(3, k)
        for block, jump in zip(r["physical"], [1, 0], strict=True):
            counts = [stable[p, k, i] for i in range(p)]
            assert counts[0] == m
            counts[0] += jump
            assert counts == block["multiplicities"]
            assert sum(counts) * (k + 1) * comb(3, k) == block["full"]
            assert block["rectangle"] == h + jump
            assert block["parent"] == t
    tail = sum(verify(row) for row in out["tests"])
    assert tail < Q(1, 10**7) < Q(out["family_error_bound"]) < Q(1, 2500)
    print("alternate family false-positive bound below 1/10000000")
    print("mixed controls, congruences, protected derivatives, all 54 decisions passed")
