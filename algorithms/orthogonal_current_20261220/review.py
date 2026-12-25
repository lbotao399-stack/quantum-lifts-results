"""A native word calculation on the entire support of the four-row test."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import product, permutations
from math import prod, factorial
from pathlib import Path
import sys
import json

base = (
    Path(__file__).resolve().parents[1]
    / "su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work"
)
sys.path[:0] = [str(base / "so8-bmn/vendor"), str(base / "so8-protected")]
from fortuity.full.letters import Q_letter  # noqa: E402
from fortuity.full.words import canon_multi  # noqa: E402
from q1d_exact import Q1d_multi  # noqa: E402

scalar = [(0, 0, (i,)) for i in range(3)]
L, M = (1, 0, ()), (0, 1, ())
one = {0: 1}


def sign(p):
    return (-1) ** sum(x > y for j, x in enumerate(p) for y in p[j + 1 :])


def times(a, b):
    r = Counter()
    for x, c in a.items():
        for y, d in b.items():
            r[x + y] += c * d
    return {x: c for x, c in r.items() if c}


def add(a, b, scale=1):
    r = Counter(a)
    for x, c in b.items():
        r[x] += c * scale
    return {x: c for x, c in r.items() if c}


def power(a, n):
    p = one
    for _ in range(n):
        p = times(p, a)
    return p


def slot(i, j):
    return 1 << (6 * (3 * i + j))


volume = {
    sum(slot(i, j) for i, j in enumerate(p)): sign(p) for p in permutations(range(3))
}


@cache
def trace(word):
    """Trace over actual oriented two-component auxiliary indices."""
    r = Counter()
    for path in product(range(2), repeat=len(word)):
        k = 0
        s = 1
        for i, u, v in zip(word, path, path[1:] + path[:1]):
            if u == v:
                k += slot(i, 0)
                if u:
                    s = -s
            else:
                k += slot(i, 1 + u)
        r[k] += s
    return {x: c for x, c in r.items() if c}


def all_quad(raw):
    """Strip the two odd polarizations and keep every maximal monomial."""
    r = Counter()
    for multi, c in raw.items():
        if any(len(w) != 2 for w in multi):
            continue
        ghosts = [x for w in multi for x in w if x == L or x == M]
        assert ghosts in ([L, M], [M, L])
        pairs = tuple(
            sorted(tuple(sorted(x[2][0] if x[2] else 3 for x in w)) for w in multi)
        )
        r[pairs] += c if ghosts[0] == L else -c
    return r


@cache
def jet_image(word, N):
    s, m = canon_multi((word,))
    if not s:
        return {}
    return {k: s * c for k, c in all_quad(Q1d_multi(m, N, "SO_odd")).items()}


def primary(word, N):
    """Reversal homotopy on ordered, uncollected words."""
    w = list(word)
    r = Counter()
    for n in range(len(w) - 1, 0, -1):
        for k in range(n):
            x, y = w[k : k + 2]
            if x != y:
                jet = 0, 0, tuple(sorted(x[2] + y[2]))
                rule = Counter()
                for c, u, v in Q_letter(jet):
                    rule[u, v] += c
                assert rule[x, y] == -rule[y, x] and abs(rule[x, y]) == 1
                for key, v in jet_image(tuple(w[:k] + [jet] + w[k + 2 :]), N).items():
                    r[key] += Fraction(v, 2 * rule[x, y])
            w[k], w[k + 1] = y, x
    assert tuple(w) == word[::-1]
    return r


def current(n, N):
    sums = defaultdict(Counter)
    for raw in product(range(3), repeat=n):
        poly = trace(raw)
        for k, w in primary(tuple(scalar[i] for i in raw), N).items():
            for x, c in poly.items():
                sums[k][x] += Fraction(c * w, 2 * n)
    return {
        k: {x: c for x, c in p.items() if c} for k, p in sums.items() if any(p.values())
    }


def dot(p, q):
    return sum(
        v * q.get(x, 0) * prod(factorial((x >> (6 * i)) & 63) for i in range(9))
        for x, v in p.items()
    )


def review(a, b, c):
    d = a + b + c
    G = trace((0, 0))
    minor = add(times(G, trace((1, 1))), power(trace((0, 1)), 2), -1)
    poly = times(power(G, (a - b) // 2), power(minor, (b - c) // 2))
    reduced = times(poly, power(volume, c - 1))
    f = times(reduced, volume)
    # Factorial pairing of the marker differential, no Cayley formula.
    adjoint = dot(f, f)
    marked = dot(reduced, reduced)
    cases = []
    assert adjoint and marked
    for N in (d - 2, d - 1):
        cubic = current(3, N)
        fifth = current(5, N)
        s = ((3, 3),)
        assert list(cubic) == [s]
        u = Fraction(dot(cubic[s], volume), dot(volume, volume))
        assert cubic[s] == {x: u * y for x, y in volume.items()}
        v = None
        for i in range(3):
            for j in range(i, 3):
                coef = times(volume, trace((i, j)))
                local = fifth.pop(((i, j), (3, 3)))
                den = -4 if i == j else -2
                w = Fraction(den * dot(coef, local), dot(coef, coef))
                if v is None:
                    v = w
                assert w == v and local == {x: v * y / den for x, y in coef.items()}
        assert not fifth
        # All possible placements amongst the identical spectator traces.
        total = u + (d - 3) // 2 * v
        functional = -4 * (-2) ** ((c - 1) // 2) * total * adjoint
        image = -8 * (-2) ** ((c - 1) // 2) * marked
        answer = Fraction(functional, image)
        cases.append((N, str(u), str(v), str(functional), str(image), str(answer)))
        print(
            N,
            "words",
            3**3 + 3**5,
            "contact",
            u,
            v,
            "value",
            functional,
            "mixed",
            image,
            "ratio",
            answer,
        )
    assert [Fraction(r[-1]) for r in cases] == [-c * (b + 1) * (a + 2), 0]
    print(
        (a, b, c),
        "terms",
        len(f),
        len(reduced),
        "denominator",
        marked,
        "numerator",
        adjoint,
    )


if __name__ == "__main__":
    control = json.loads(
        (
            Path(__file__).resolve().parents[1]
            / "so7_recombination_20261204/calibration_receipt.json"
        ).read_text()
    )
    assert control["target_rows"][1][0][1] == [[[0, 1, []], [1, 0, []]]]
    assert control["native_first_quantum"][1] == ["-10"] * 3
    for i in range(3):
        jet = 0, 0, tuple(j for j in range(3) if j != i)
        v = jet_image((scalar[i], jet), 7)
        assert v == {((3, 3),): (-1) ** i * 20}
    print("SO7 quadratic calibration compact ML -10 native LM 20")
    for t in ((3, 3, 3), (33, 7, 3), (31, 9, 5), (29, 11, 7)):
        review(*t)
