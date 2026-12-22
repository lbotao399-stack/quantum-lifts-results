"""Exact tests of the charged contractions and the two-background comparison."""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations


def add(*terms):
    a = defaultdict(int)
    for term in terms:
        for i, v in term.items():
            a[i] += v
    return {i: v for i, v in a.items() if v}


def apply(w, v, derivative=False):
    """Left multiplication by w, or contraction with its dual coordinates."""
    a = defaultdict(int)
    for j, x in w.items():
        for i, y in v.items():
            if bool(i & (1 << j)) == derivative:
                sign = (-1) ** ((i & ((1 << j) - 1)).bit_count())
                a[i ^ (1 << j)] += sign * x * y
    return {i: v for i, v in a.items() if v}


def form(weights, f):
    return {3 * i + f: x for i, x in enumerate(weights) if x}


def inverse(weights, f):
    w = form(weights, f)
    return {j: Fraction(1, x * len(w)) for j, x in w.items()}


def edge_product(p):
    v = {0: (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])}
    for i, j in reversed(list(zip(p, p[1:]))):
        for f in (2, 1, 0):
            v = apply({3 * i + f: 1, 3 * j + f: -1}, v)
    return v


def contraction():
    # The two independent background directions need not have the same kernel.
    path = edge_product((0, 1, 2))
    assert all(edge_product(p) == path for p in permutations(range(3)))
    word = sum(1 << k for k in (1, 2, 3, 5, 6, 7))
    assert path[word] == -1
    count = 0
    for w in [(1, -1, 0), (2, -3, 1), (0, -4, 4), (2, 0, -2)]:
        v = (1, -2, 1)
        a, b, c = form(w, 1), form(v, 0), form(v, 2)
        h, g = inverse(w, 1), inverse(v, 0)
        for s in h, g:
            def act(q):
                return apply(s, q, True)

            for i in range(512):
                x = {i: 1}
                for u in (a, b, c):
                    expected = x if (s == h and u == a) or (s == g and u == b) else {}
                    assert add(act(apply(u, x)), apply(u, act(x))) == expected
                    count += 1
                assert not act(act(x))
            assert apply(add(a, b), act(path)) == path
            assert not apply(c, act(path))
            # Difference of the two primitives is a boundary on the overlap.
        p, q = apply(h, path, True), apply(g, path, True)
        assert apply(add(a, b), apply(g, p, True)) == add(p, {i: -v for i, v in q.items()})
    print("ordered paths 6, native exterior coefficient", path[word])
    print("weighted anticommutators", count, "overlap primitives 4")


def slice():
    # Pair of omitted letters: constant ghost and scalar in direction one.
    checked = 0
    for w in ({0: 2, 1: -3, 2: 5}, {1: 4}, {0: -3, 1: 2}):
        h = {1: Fraction(1, w[1])}
        for omitted in ((), (0, 2)):
            def proj(x):
                return {i: v for i, v in x.items() if i not in omitted}

            def d(v):
                return proj(apply(w, v, True))

            def s(v):
                return proj(apply(h, v))

            for i in range(8):
                v = proj({i: 1})
                assert not d(d(v))
                assert add(d(s(v)), s(d(v))) == v
                checked += bool(v)
    print("charged coefficient pairs, basis entries checked", checked)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    contraction()
    slice()
