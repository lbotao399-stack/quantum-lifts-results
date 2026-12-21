"""Exact group averages for all ranks, with small-rank tensor projections."""

from collections import Counter
from functools import cache
from itertools import permutations
from math import prod
import sympy as sy
import three


def loops(p, q):
    inv = [0] * len(q)
    for i, k in enumerate(q):
        inv[k] = i
    unseen = set(range(len(p)))
    ans = []
    while unseen:
        i = min(unseen)
        size = 0
        while i in unseen:
            unseen.remove(i)
            size += 1
            i = inv[p[i]]
        ans.append(size)
    return tuple(sorted(ans))


@cache
def permutations6():
    data = list(permutations(range(6)))
    types = [loops(p, data[0]) for p in data]
    labels = list(dict.fromkeys(types))
    entries = []
    for t in labels:
        p = data[types.index(t)]
        entries.append(
            Counter((label, len(loops(p, q))) for label, q in zip(types, data))
        )
    return labels, entries


def system(unitary):
    labels, counts = permutations6() if unitary else three.scheme(6)
    N = sy.Symbol("N")
    M = sy.Matrix(
        [
            [sum(v[label, k] * N**k for k in range(1, 7)) for label in labels]
            for v in counts
        ]
    )
    col = M.inv(method="DM")[:, 0].applyfunc(sy.cancel)
    assert (M * col - sy.eye(len(labels))[:, 0]).applyfunc(sy.cancel).is_zero_matrix
    return labels, M, col


def direct(labels, M, N, d):
    V = [[int(x) for x in r] for r in M.subs(N, d).tolist()]
    rows = [[sum(u * v for u, v in zip(r, c)) for c in zip(*V)] + [r[0]] for r in V]
    w, rank = three.solve(rows)
    return dict(zip(labels, w)), rank


def unitary_tensors():
    # Two determinants, with the three traceless directions supported
    # on four diagonal entries. Permutations here pair U with bar(U).
    h = [(1, -1, 0, 0), (1, 1, -2, 0), (1, 1, 1, -3)]
    perms = list(permutations(range(3)))

    def sign(t):
        return (-1) ** sum(u > v for i, u in enumerate(t) for v in t[i + 1 :])

    words = [(p + q, sign(p) * sign(q)) for p in perms for q in perms]

    def weight(p):
        unseen = set(range(6))
        cycles = []
        while unseen:
            i = min(unseen)
            a = []
            while i in unseen:
                a.append(i)
                unseen.remove(i)
                i = p[i]
            cycles.append(a)
        return sum(
            z
            * prod(
                sum(prod(h[word[i]][j] for i in a) for j in range(4)) for a in cycles
            )
            for word, z in words
        )

    return {p: w for p in permutations(range(6)) if (w := weight(p))}


def unitary(n):
    labels, M, col = system(True)
    N = sy.Symbol("N")
    t = unitary_tensors()
    cnt = Counter()
    for i, v in t.items():
        for j, z in t.items():
            cnt[loops(i, j)] += v * z

    def value(w):
        # Each determinant is antisymmetrized on both sides, giving 3! twice.
        return sy.factor(
            sum(w[k] * v for k, v in cnt.items()) / sy.Integer(36 * 144**2)
        )

    out = value(dict(zip(labels, col))).subs(N, n)
    ranks = []
    for r in (4, 5, 6, 7):
        w, h = direct(labels, M, N, r)
        ranks.append(h)
        assert value(w) == out.subs(n, r)
    return out, ranks


def contractions(group, row):
    v = three.tensors(row, group, False)
    z = three.tensors((1, 1, 2, 2, 3, 3), group, True)
    cnt = Counter()
    for a, p in v.items():
        for b, q in z.items():
            cnt[three.cycles(a, b)] += p * q
    return {k: w for k, w in cnt.items() if w}


def ordered(n):
    labels, M, col = system(False)
    N = sy.Symbol("N")
    W = dict(zip(labels, col))
    rows = [(1, 1, 2, 2, 3, 3), (1, 1, 2, 3, 2, 3), (1, 2, 2, 3, 3, 1)]
    result = {}
    for g in "BC":
        D = 2 * n + 1 if g == "B" else -2 * n
        matrices = [contractions(g, r) for r in rows]
        vals = [
            sy.factor(sum(W[k] * v for k, v in cnt.items()).subs(N, D))
            for cnt in matrices
        ]
        seen = Counter()
        for r in set(permutations(rows[0])):
            kinds = len(
                set(tuple(sorted(r[i : i + 2])) for i in (0, 2, 4) if r[i] != r[i + 1])
            )
            assert kinds in (0, 1, 3)
            t = (0, 1, 3).index(kinds)
            assert contractions(g, r) == matrices[t]
            seen[t] += 1
        assert seen == {0: 6, 1: 36, 2: 48}
        ranks = []
        for m in range(3, 8):
            v, h = direct(labels, M, N, int(D.subs(n, m)))
            ranks.append(h)
            for i, r in enumerate(rows):
                exact = sum(v[k] * z for k, z in matrices[i].items())
                assert vals[i].subs(n, m) == exact == three.integrate(m, g, r, rows[0])
        a, b, c = vals
        det = sy.factor(6 * (a - 3 * b + 2 * c))
        # The universal inverse applies at these ranks. Singular Gram
        # matrices were solved separately in the preceding loop.
        assert ranks[-1] == 11
        result[g] = (det, vals, ranks)
    diff = [sy.factor(x - y) for x, y in zip(result["B"][1], result["C"][1])]
    assert sy.cancel(diff[0] + 2 * diff[1]) == sy.cancel(diff[0] - 4 * diff[2]) == 0
    return result
