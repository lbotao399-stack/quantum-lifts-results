"""Literal incidence checks of the marked word calculation over the integers."""

from collections import Counter
from itertools import combinations, product
from fractions import Fraction
from math import comb
import local


def sign(k):
    return (-1) ** k


def contract(i, j):
    # The epsilon determinant on the two components. A cut has one odd end.
    if (i < 2) == (j < 2) or i % 2 == j % 2:
        return 0
    return sign(i % 2)


def degree(path):
    i, w, j = path
    return i // 2 + j // 2


def reduce_path(path):
    i, w, j = path
    # On the join homology only symmetric words of singles remain.
    q = sign(len(w) - 1 + (i // 2) * (j // 2))
    v = tuple(sorted(w))
    if i == j and q < 0:
        return 0, None
    if i > j:
        return q, (j, v, i)
    return 1, (i, v, j)


def canonical(terms):
    table = Counter()
    for paths, c in terms:
        v = []
        for path in paths:
            a, p = reduce_path(path)
            if not a:
                break
            for t in v:
                if p == t and degree(p) % 2:
                    c = 0
                if t > p:
                    c *= sign(degree(t) * degree(p))
            v.append(p)
            c *= a
        else:
            table[tuple(sorted(v))] += c
    return {k: x for k, x in table.items() if x}


def cut(path):
    i, w, j = path
    for a, b in product(range(4), repeat=2):
        c = contract(a, b) * sign(i // 2)
        if not c:
            continue
        for p in range(1, len(w)):
            yield ((i, w[:p], a), (b, w[p:], j)), c


def marked(path):
    i, w, j = path
    n = len(w)
    assert set(w) == {0}
    # Twice the path homotopy. u=1, v=2.
    for p, q in combinations(range(n + 1), 2):
        for r, s in ((1, 2), (2, 1)):
            z = [0] * (n + 1)
            z[p], z[q] = r, s
            yield (i, tuple(z), j), s - r


def imbalance(path):
    # delta H - H delta
    for z, c in marked(path):
        for paths, b in cut(z):
            yield paths, c * b
    for (a, b), c in cut(path):
        for z, h in marked(a):
            yield (z, b), -c * h
        for z, h in marked(b):
            yield (a, z), -c * h


def separated(path):
    i, w, j = path
    for a, b in product(range(4), repeat=2):
        for p in range(1, len(w) + 1):
            q = len(w) + 1 - p
            for r, s in ((1, 2), (2, 1)):
                yield (
                    ((i, (r,) + (0,) * (p - 1), a), (b, (s,) + (0,) * (q - 1), j)),
                    (sign(i // 2) * contract(a, b) * (s - r) * p * q),
                )


def join_check(k):
    v = Counter()
    for (_, w, _), n in marked((0, (0,) * k, 0)):
        for p in range(k):
            i, j = w[p : p + 2]
            if i != j:
                v[w[:p] + ((min(i, j), max(i, j)),) + w[p + 2 :]] += n * (
                    1 if i < j else -1
                )
    assert {w: n for w, n in v.items() if n} == {
        (0,) * i + ((1, 2),) + (0,) * (k - 1 - i): 2 for i in range(k)
    }


def two_cuts(path):
    for (x, y), e in cut(path):
        for (u, v), h in cut(x):
            yield (u, v, y), e * h
        for (u, v), h in cut(y):
            yield (x, u, v), e * h * sign(degree(x))


def circle(k):
    # delta H delta L_k / k, with the factor of two retained.
    left = []
    for i, j in product(range(4), repeat=2):
        if not contract(j, i):
            continue
        for z, h in marked((i, (0,) * k, j)):
            left.extend((p, contract(j, i) * c * h) for p, c in cut(z))
    right = []
    for i, a, b, j in product(range(4), repeat=4):
        c = contract(a, b) * contract(j, i) * sign(i // 2)
        if c:
            for p in range(1, k + 1):
                q = k + 1 - p
                for r, s in ((1, 2), (2, 1)):
                    right.append(
                        (
                            (
                                (i, (r,) + (0,) * (p - 1), a),
                                (b, (s,) + (0,) * (q - 1), j),
                            ),
                            c * p * q * (s - r),
                        )
                    )
    assert canonical(left) == canonical(right) and canonical(right)


def spin_checks():
    # Re-expand the recorded spin couplings into raw ordered endpoint pairs.
    count = 0
    for k in range(1, 8):
        for s in local.gens(k):
            if s == "L":
                row = canonical(
                    [
                        (((i, (0,) * k, j),), k * contract(j, i))
                        for i, j in product(range(4), repeat=2)
                    ]
                )
                dest = canonical(
                    [(((0, (0,) * k, 3),), -2 * k), (((1, (0,) * k, 2),), 2 * k)]
                )
                assert row == dest and list(local.rules((k, s), "cut")) == [
                    (((k, "D"),), -2 * k)
                ]
                continue
            for op in ["cut", "ins"]:
                if op == "ins" and k == 7:
                    continue
                raw = []
                for i, j, c in local.expansion(k, s):
                    p = (i, (0,) * k, j)
                    for path, b in cut(p) if op == "cut" else imbalance(p):
                        raw.append((path, b * c))
                dest = []
                for (a, b), f in local.rules((k, s), op):
                    m, n = a[0], b[0]
                    if op == "ins":
                        f *= m * n
                    # Expand highest coupling [xy]^r directly into endpoint monomials.
                    r = local.spin(a) + local.spin(b) - local.spin((k, s))
                    for l in range(r + 1):
                        for i, x, c in local.expansion(*a, l):
                            for y, j, h in local.expansion(*b, r - l):
                                for u, v in (
                                    [(0, 0)] if op == "cut" else [(1, 2), (2, 1)]
                                ):
                                    z = f * comb(r, l) * sign(l) * c * h
                                    dest.append(
                                        (
                                            (
                                                (i, (u,) + (0,) * (m - 1), x),
                                                (y, (v,) + (0,) * (n - 1), j),
                                            ),
                                            z if op == "cut" else z * (v - u),
                                        )
                                    )
                assert canonical(dest) == canonical(raw), (k, s, op)
                count += 1
    print("re-expanded spin coefficients", count)


def rotation(w):
    return min(w[i:] + w[:i] for i in range(len(w)))


def check_marks():
    n = 0
    for k in range(2, 19, 2):
        for m in range(max(1, k - 6), min(12, k) + 1):
            actual = Counter()
            ordered = Counter()
            for v in combinations(range(k), m):
                h = tuple(b - a for a, b in zip(v, v[1:] + (v[0] + k,)))
                actual[rotation(h)] += 1
                n += 1
                if v[0] == 0:
                    ordered[rotation(h)] += Fraction(k, m)
            assert actual == ordered
    print("individual marked circles", n)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for k in range(1, 8):
        join_check(k)
        for i, j in product(range(4), repeat=2):
            p = (i, (0,) * k, j)
            assert not canonical(two_cuts(p))
            assert canonical(imbalance(p)) == canonical(separated(p))
        if k % 2 == 0:
            circle(k)
    print("7 join identities, 112 double cuts and path commutators, 3 hook cuts")
    spin_checks()
    check_marks()
