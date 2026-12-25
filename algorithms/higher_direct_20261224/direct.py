"""Direct ordered SO coefficient and its cancellation, using exact rational words."""

from collections import Counter
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parents[1]
WORK = BASE / "su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work"
sys.path[:0] = [
    str(WORK / "so8-bmn/vendor"),
    str(WORK / "so8-protected"),
    str(BASE / "pure_jet_orders_20261205"),
]
from q1d_exact import Q1d_multi  # noqa: E402
from q2d_exact import Q2d_multi, contract  # noqa: E402
from fan_action import theta_rule  # noqa: E402
from fan_moments import integral, moment  # noqa: E402

FULL = (0, 1, 2)


def clean(a):
    return {i: x for i, x in a.items() if x}


def bracket(a, b):
    c = Counter()
    for x, u in a.items():
        for y, v in b.items():
            c[x + y] += u * v
            c[y + x] -= u * v
    return clean(c)


def right(a, n):
    for _ in range(n):
        a = bracket(a, {"H": 1})
    return a


def cyclic(w):
    k = w.index("A")
    return w[k:] + w[:k]


def trace(a):
    out = Counter()
    for w, v in a.items():
        out[cyclic(w + "B")] += v
    return clean(out)


def edge_words(n, a, b):
    # Contract the (n+1) separate defining traces left to right, summing
    # both SO completeness terms at each edge. No skew-reversal quotient.
    partial = {("H", 0, a): 1, ("H", a, 0): -1}
    for i in range(n):
        out = Counter()
        end = b if i == n - 1 else i + 1
        for w, c in partial.items():
            for v, s in ((["H", i, end], 1), (["H", end, i], -1)):
                for z, words in contract([list(w), v], i, "SO_odd"):
                    (q,) = words
                    out[tuple(q)] += c * s * z
        partial = clean(out)
    answer = Counter()
    for w, c in partial.items():
        answer[cyclic("".join(w))] += c
    return clean(answer)


def ordered(n):
    volume = integral(n, (0,) * (4 * n))
    assert volume * factorial(n) ** 3 * (n + 1) == 1
    per_path = (-1) ** (n + 1) * 2**n * volume
    sign = {(u, v): s for s, u, v in theta_rule((FULL,) * (n + 1))}
    assert sign[(), FULL] == -sign[FULL, ()] == (-1) ** n
    prefactor = factorial(n + 1) * per_path * factorial(n) ** 2 / 2
    out = Counter()
    for a, b, s in (
        ("A", "B", sign[(), FULL]),
        ("B", "A", (-1) ** n * sign[FULL, ()]),
    ):
        col = edge_words(n, a, b)
        for w, c in col.items():
            out[w] += prefactor * s * c
    return clean(out)


def native(n):
    phi, f = (0, 0, (0,)), (0, 0, FULL)
    a, b = (n, 0, ()), (0, n, FULL)
    lookup = {a: "A", b: "B", phi: "H"}
    action = {1: Q1d_multi, 2: Q2d_multi}[n]
    output = action(((phi, f),) * (n + 1), 13, "SO_odd")
    answer = Counter()
    for word, c in output.items():
        if {x for tr in word for x in tr} == lookup.keys():
            (tr,) = word
            answer[cyclic("".join(lookup[x] for x in tr))] += c
    return clean(answer)


def composite(r, k, values):
    m = r - k
    raw = Counter()
    for j in range(1, m + 2):
        powers = tuple(k * int(i == j) for i in range(1, m + 2))
        b = moment((0,) * (m + 1), powers)
        weight = F(comb(r + 1, k + 1) * comb(r, k), m + 1) * b
        assert weight == comb(j + k - 1, k)
        # The first odd spectator contributes a minus. The differentiated
        # field strength goes to position j of the second path.
        term = right(
            bracket(right({"B": 1}, j - 1), right({"A": 1}, k + 1)),
            m + 1 - j,
        )
        for w, c in term.items():
            raw[w] -= values[k] * values[m] * weight * c
    return clean(raw)


def run():
    def letter(indices):
        return (0, 0, tuple(int(i) - 1 for i in indices))

    for n in (13, 17, 19, 21, 23, 27):
        d1, d2 = [
            Q1d_multi(((letter(a), letter(b)),), n, "SO_odd")
            for a, b in (("1", "123"), ("13", "12"))
        ]
        assert len(d1) == 2 and d1 == {w: -v for w, v in d2.items()}
        assert set(d1.values()) == {4 * (n - 2), -4 * (n - 2)}
    values = {}
    for r in range(1, 17):
        observed = ordered(r)
        if r <= 2:
            assert observed == native(r)
        values[r] = observed["A" + "H" * (r + 1) + "B"]
        assert values[r] == -((-4) ** r)
        assert observed == trace(right({"A": values[r]}, r + 1))
    print("SO trace coefficients through order 9", *map(int, list(values.values())[:9]))
    count = moments = 0
    switch = str.maketrans("AB", "BA")
    for r in range(2, 17):
        direct = right({"AB": values[r], "BA": -values[r]}, r + 1)
        for k in range(1, r):
            out = Counter(direct)
            out.update(composite(r, k, values))
            out.subtract(
                {w.translate(switch): c for w, c in composite(r, r - k, values).items()}
            )
            assert not clean(out) and direct
            count += 1
            moments += r - k + 1
    print("native orders 1,2 agree, ordered ghost splits", count, "moments", moments)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    run()
