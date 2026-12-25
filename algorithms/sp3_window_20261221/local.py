"""Elementary covariant maps on two endpoint colours and their spin couplings."""

from collections import defaultdict, Counter
from itertools import product
from math import comb
from fractions import Fraction as Q
from functools import cache
import sys

P = 251


def mod(x):
    return x.numerator * pow(x.denominator, -1, P) % P


def pm(i):
    return 1 - 2 * (i & 1)


def sym(k, s):
    return s in "BO" or (s == "A" and not k % 2) or (s == "C" and k % 2)


def spin(g):
    return int(sym(*g))


def idx(k, s):
    return (
        1 + k * 6 + ("ABDCL0" if P == 251 else "ACDBL0").index(s) if s != "O" else 118
    )


def gens(k):
    return ["A", "B", "D", "C"] + (["L"] if k % 2 == 0 else [])


def expansion(k, s, m=0):
    if s == "L":
        return [(4, 4, 1)]
    i = {"A": 0, "B": 0, "D": 0, "C": 2}[s]
    j = {"A": 0, "B": 2, "D": 2, "C": 2}[s]
    if s == "B" and m == 1:
        return [(i, j + 1, Q(1, 2)), (i + 1, j, Q(1, 2))]
    if s == "D":
        return [(0, 3, 1), (1, 2, -1)]
    if not sym(k, s):
        return [(i, j + 1, Q(1, 2)), (i + 1, j, Q(-1, 2))]
    return [(i + (m == 2), j + (m > 0), 1)]


def terms(k, i, j):
    if i > j:
        f = pm(k + (i // 2) * (j // 2))
        for g, h, u in terms(k, j, i):
            yield g, h, u * f
    elif (i // 2) == (j // 2):
        s = "A" if i < 2 else "C"
        if sym(k, s):
            yield (k, s), i % 2 + j % 2, 1
        elif i != j:
            yield (k, s), 0, 1
    else:
        yield (k, "B"), i % 2 + j % 2, 1
        if i % 2 != j % 2:
            yield (k, "D"), 0, Q(pm(i), 2)


# Basic spin-j irrep uses the monomials x^(2j-i)y^i. Use the
# alternating bracket to embed the output into the two inputs.
def tri(a, b):
    return range(abs(a - b), a + b + 1)


@cache
def cg(a, b, c, i=0):
    assert c in tri(a, b)
    q = a + b - c
    v = Counter()
    for j in range(q + 1):
        for k in range(max(0, i - 2 * b + q), min(i, 2 * a - q) + 1):
            v[j + k, q - j + i - k] += Q(
                pm(j) * comb(q, j) * comb(2 * a - q, k) * comb(2 * b - q, i - k),
                comb(2 * c, i),
            )
    return {ij: x for ij, x in v.items() if x}


def couple(a, b, c, u, d):
    v = Counter()
    for (i, j), x in cg(u, c, d).items():
        for (h, l), y in cg(a, b, u, i).items():
            v[h, l, j] += x * y
    return v


def coordinates(a, b, c, d, m):
    rows = [(u, couple(a, b, c, u, d)) for u in tri(a, b) if d in tri(u, c)]
    z = {}
    v = Counter(m)
    for u, r in sorted(rows, reverse=True, key=lambda o: o[0]):
        # x1^... y2^(a+b-u) y3^(u+c-d)
        t = (0, a + b - u, u + c - d)
        assert r[t] == 1
        f = v[t]
        if f:
            z[u] = f
            for key, x in r.items():
                v[key] -= f * x
    assert not any(v.values()), (a, b, c, d, v)
    return z


def exchange(a, b, c, d, u):
    m = couple(a, b, c, u, d)
    return coordinates(a, c, b, d, {(i, k, j): x for (i, j, k), x in m.items()})


def split(a, b, c, d, r):
    m = Counter()
    for (i, j), x in cg(a, r, d).items():
        for (h, l), y in cg(b, c, r, j).items():
            m[i, h, l] += x * y
    return coordinates(a, b, c, d, m)


def rules(g, op):
    k, s = g
    if s == "L":
        if op == "cut":
            yield ((k, "D"),), 2 * k
        return
    z = defaultdict(Counter)

    def add(a, v, f):
        for u in product(*a):
            d = f
            for x, y, h in u:
                d *= h
            z[tuple(x for x, _, _ in u)][tuple(y for _, y, _ in u)] += d

    for i, j, x in expansion(k, s):
        if op in ("T", "U", "O"):
            for left in (0, 1):
                a = (i, j)[left]
                f = x * pm((i // 2) * left)
                if (a < 2) != (op == "U"):
                    continue
                if op == "O":
                    for v in (0, 1):
                        d = terms(k, i, v) if left else terms(k, v, j)
                        add([d, [((0, "O"), 1 - v + a % 2, 1)]], 0, f * pm(v))
                else:
                    d = terms(k, i, a ^ 2) if left else terms(k, a ^ 2, j)
                    add([d], 0, f)
        elif op in ("cut", "ins"):
            length = k + int(op == "ins")
            for r in range(1, length):
                for v in range(4):
                    add(
                        [terms(r, i, v), terms(length - r, 3 - v, j)],
                        0,
                        x * pm(i // 2 + v + v // 2),
                    )
    for groups, val in z.items():
        if not any(val.values()):
            continue
        if len(groups) == 1:
            assert spin(g) == spin(groups[0]) and len(val) == 1
            yield groups, val[0,]
        else:
            a, b = map(spin, groups)
            t = cg(a, b, spin(g))
            f = val[next(iter(t))] / Q(next(iter(t.values())))
            assert all(val[q] == f * t.get(q, 0) for q in set(val) | set(t)), (
                g,
                op,
                groups,
                val,
                t,
            )
            yield groups, f


def u0(k, s, m):
    out = Counter()
    for i, j, x in expansion(k, s, m):
        if i < 2:
            for v, z, y in terms(k, i + 2, j):
                out[v, z] += x * y * pm(i)
        if j < 2:
            for v, z, y in terms(k, i, j + 2):
                out[v, z] += x * y * pm(j + i // 2)
    return out


def twist(k, s):
    for z in gens(k):
        if z == "L":
            continue
        a, b = spin((k, z)), spin((k, s))
        if 1 not in tri(a, b):
            continue
        f = 0
        for (i, j), x in cg(a, b, 1, 1).items():
            f += (
                x
                * u0(k, s, j)[(k, z), 2 * a - i]
                * pm(i)
                / ((2 * a + 1) * comb(2 * a, i))
            )
        assert not isinstance(f, float)
        if f:
            yield (k, z), f


def build():
    g = [(0, "O")] + [(k, s) for k in range(1, 15) for s in gens(k)]
    print(P, len(g))
    for k, s in sorted(g, key=lambda u: idx(*u)):
        print(
            idx(k, s),
            k,
            s,
            spin((k, s)),
            1 if s in ("D", "B") else 2 if s == "C" else 0,
        )
    for i, op in enumerate(["cut", "T", "O", "U"]):
        for a in g[1:]:
            for v, f in rules(a, op):
                print(i, idx(*a), idx(*v[0]), idx(*v[1]) if len(v) == 2 else 0, mod(f))
    for k, s in g[1:]:
        if s != "L":
            for v, f in twist(k, s):
                print(4, idx(k, s), idx(*v), 0, mod(f))
    print(-1)
    for a, b, c in product(range(20), range(2), range(2)):
        for u in tri(a, b):
            for d in tri(u, c):
                for v, x in exchange(a, b, c, d, u).items():
                    print(0, a, b, c, d, u, v, mod(x))
        for r in tri(b, c):
            if r > 1:
                continue
            for d in tri(a, r):
                for u, x in split(a, b, c, d, r).items():
                    print(1, a, b, c, d, r, u, mod(x))
    print(-1)


if __name__ == "__main__":
    P = int(sys.argv[1])
    build()
