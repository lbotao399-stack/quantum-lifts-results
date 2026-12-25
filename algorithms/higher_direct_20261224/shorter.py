"""Check the mixed jet, the polarised word and the finite-colour tests."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from direct import (
    FULL,
    Q1d_multi,
    Q2d_multi,
    clean,
    cyclic,
    ordered,
    right,
    theta_rule,
    trace,
)
from planes import CASES, weights


def native(r, pair):
    h = (0, 0, (0,))
    f = (0, 0, FULL)
    m = (0, 0, (1,))
    a, b = (r, 0, ()), (0, r, pair)
    lookup = {h: "H", m: "M", a: "A", b: "B"}
    act = {1: Q1d_multi, 2: Q2d_multi}[r]
    answer = Counter()
    for term, v in act(((h, f),) * r + ((m, (0, 0, pair)),), 13, "SO_odd").items():
        if {x for tr in term for x in tr} == lookup.keys():
            (tr,) = term
            w = "".join(map(lookup.get, tr))
            answer[cyclic(w)] += v * (-1) ** int(w.index("B") < w.index("A"))
    return clean(answer)


def polarise(poly):
    answer = Counter()
    for w, v in poly.items():
        for j, x in enumerate(w):
            if x == "H":
                answer[w[:j] + "M" + w[j + 1 :]] += v
    return clean(answer)


def check_paths():
    checks = 0
    for r in range(1, 17):
        for pair in combinations(FULL, 2):
            for j in range(r + 1):
                entries = [FULL] * (r + 1)
                entries[j] = pair
                ends = {
                    (s, t): v
                    for v, s, t in theta_rule(tuple(entries))
                    if not s or not t
                }
                assert ends == {((), pair): (-1) ** r, (pair, ()): (-1) ** r}
                checks += 1
            if r <= 2:
                assert native(r, pair) == polarise(
                    trace(right({"A": Fraction(-((-4) ** r), r + 1)}, r + 1))
                )
        assert polarise(ordered(r)) == polarise(
            trace(right({"A": -((-4) ** r)}, r + 1))
        )
    print("marked placements", checks, "native pair and triple comparisons", 6)


def check_colours(n):
    rank = n // 2
    labels = set(range(-rank, rank + 1))
    if n % 2 == 0:
        labels.remove(0)
    # A five-element set either has a pair or has five distinct absolute
    # values. Signed permutations reduce all possibilities to these three.
    for pairs in range(3):
        fresh = set(range(1, 6 - pairs)) | set(range(-pairs, 0))
        assert len(fresh) == 5 and fresh <= labels
        links = set()
        for w in labels:
            seen = set()
            for u in fresh - {w, -w}:
                v = next(iter(fresh - {u, -u, w, -w}))
                assert -v != w and u != v and -w != u and w != v
                seen.add(u)
                links.add((u, w))
            assert len(seen) >= 2
        triangle = sorted({abs(x) for x in fresh})[:3]
        assert all((i, j) in links for i, j in combinations(triangle, 2))
        assert all(any((i, j) in links for i in triangle) for j in labels)
    # Evaluate all root strings on a base-ten regular diagonal.
    z = {
        i: (10 ** (i - 1) if i > 0 else -(10 ** (-i - 1)) if i < 0 else 0)
        for i in labels
    }
    roots = {z[i] + z[j] for i, j in combinations(labels, 2) if i != -j}
    assert len(roots) == n * (n - 1) // 2 - rank and not roots.intersection(
        2 * x for x in roots
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_paths()
    for n, p, r, *_ in CASES[:6]:
        check_colours(n + 2)
        assert n + 2 - 2 * (p - r) >= 6
        print(
            "SO",
            n + 2,
            "level and weights",
            *weights(n, p, r, 1, r),
            "coefficient",
            2 ** (r - 2),
        )
