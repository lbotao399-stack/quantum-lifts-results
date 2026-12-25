"""The complete scalar singlet radial form from the fundamental Wick projectors."""

import sympy as sy
from itertools import permutations, product
from collections import Counter
from functools import cache
from fractions import Fraction as Q


perm = list(permutations(range(3)))


def sign(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])


def translate(s, p):
    return tuple(tuple(p[i] for i in t) for t in s)


def cycle(t):
    return min(t[i:] + t[:i] for i in range(len(t)))


def canonical(s, g):
    out = []
    fac = 1
    for t in s:
        a = cycle(t)
        if g != "A":
            b = cycle(t[::-1])
            if a == b and len(t) % 2:
                return (), 0
            if b < a:
                a, fac = b, fac * (-1) ** len(t)
        out.append(a)
    return tuple(sorted(out)), fac


def projected(s, g):
    out = Counter()
    for p, q in product(perm, repeat=2):
        a, b = canonical(translate(s, p + q), g)
        out[a] += b * sign(p) * sign(q)
    return {k: x for k, x in sorted(out.items()) if x}


def notation(s):
    return ".".join("".join(str(x + 1) for x in t) for t in s)


def allbasis(g):
    rows = []
    bc = {}
    for sizes in [(2, 2, 2), (4, 2), (3, 3), (6,)]:
        cuts = [sum(sizes[:i]) for i in range(len(sizes) + 1)]
        for p in permutations(range(6)):
            a = tuple(p[i:j] for i, j in zip(cuts, cuts[1:]))
            v = projected(a, g)
            if not v:
                continue
            for k, e in bc.items():
                if k in v:
                    u = Q(v[k], e[k])
                    for j, r in e.items():
                        v[j] = v.get(j, 0) - u * r
                    v = {i: coefficient for i, coefficient in v.items() if coefficient}
            if v:
                bc[min(v)] = v
                rows.append(a)
    return rows


def assigned(s, flip):
    occ = [0, 0, 0]
    nxt = [0] * 6
    for t in s:
        a = []
        for i in t:
            a.append(i + 3 * (occ[i] ^ flip[i]))
            occ[i] += 1
        for j, k in zip(a, a[1:] + a[:1]):
            nxt[j] = k
    assert occ == [2, 2, 2]
    return nxt


def wires(L, R, mask, g):
    # L and R mark the next matrix entry around each trace.
    links = [[] for i in range(12)]

    def pair(i, j, jform=False):
        links[i].append((j, int(jform)))
        links[j].append((i, -int(jform)))

    power = 0
    s = 1
    for i in range(6):
        if mask & (1 << i):
            s = -s
            if g == "A":
                power -= 1
                pair(i, L[i])
                pair(6 + i, 6 + R[i])
            else:
                pair(i, 6 + i, g == "C")
                pair(L[i], 6 + R[i], g == "C")
        else:
            pair(i, 6 + R[i])
            pair(L[i], 6 + i)
    for start in range(12):
        if not links[start]:
            continue
        cur = start
        steps = 0
        while links[cur]:
            j, v = links[cur].pop()
            links[j].remove((cur, -v))
            if v:
                if v < 0:
                    s = -s
                steps += 1
            cur = j
        assert cur == start
        if steps % 2:
            return 0, 0
        s *= (-1) ** (steps // 2)
        power += 1
    return power, s


@cache
def wick(L, R, g):
    x = assigned(L, (0, 0, 0))
    sums = Counter()
    for flip in product(range(2), repeat=3):
        y = assigned(tuple(t[::-1] for t in R), flip)
        for mask in range(64):
            k, v = wires(x, y, mask, g)
            sums[k] += v
    return tuple((k, Q(v, 1 if g == "A" else 64)) for k, v in sums.items() if v)


def gram(L, R, g):
    tot = Counter()
    for a, v in L.items():
        for b, w in R.items():

            def order(p):
                a1, s = canonical(translate(a, p), g)
                b1, t = canonical(translate(b, p), g)
                return (*sorted([a1, b1]), s * t)

            u, z, sg = min(map(order, perm))
            for k, c in wick(u, z, g):
                tot[k] += sg * v * w * c
    return {k: c for k, c in sorted(tot.items()) if c}


def system(g):
    basis = allbasis(g)
    assert len(basis) == 5
    vals = []
    for a in basis:
        v = projected(a, g)
        vals.append({k: w / Q(6) for k, w in v.items()})
    M = [[gram(v, w, g) for w in vals] for v in vals]
    assert all(M[i][j] == M[j][i] for i in range(5) for j in range(5))
    words = list(map(notation, basis))
    assert words == ["14.25.36", "1245.36", "123.456", "123456", "124356"]
    assert sum(vals[0].values()) == 0  # evaluation on three identical scalar directions
    return M, words, [{notation(k): str(x) for k, x in v.items()} for v in vals]


def compute(g, n):
    raw, words, polynomials = system(g)
    size = {"A": n, "C": 2 * n, "B": 2 * n + 1}[g]
    d = n**2 - 1 if g == "A" else n * (2 * n + 1)
    M = sy.Matrix(
        [[sum(size**k * c for k, c in col.items()) for col in row] for row in raw]
    )
    assert sy.cancel(M[0, 0] - 24 * d * (d - 1) * (d - 2)) == 0
    full = sy.factor(M.det(method="domain-ge"))
    sub = M[1:, 1:]
    boundary = sy.factor(sub.det(method="domain-ge"))
    low = 4 if g == "A" else 3
    for det in [full, boundary]:
        num, den = sy.fraction(det)
        for h in [num, den]:
            p = sy.Poly(h.subs(n, n + low), n)
            assert p.nth(0) > 0 and min(p.all_coeffs()) >= 0
    vec = sy.Matrix([1, *(sub.inv(method="DM") * (-M[1:, 0]))]).applyfunc(sy.factor)
    orth = (M * vec).applyfunc(sy.factor)
    assert list(orth)[1:] == [0] * 4
    assert sy.cancel(orth[0] - full / boundary) == 0
    norm = sy.factor(orth[0] / (2 * d) ** 3)
    return norm, {
        "alternating_words": words,
        "polynomials": polynomials,
        "matrix": [[str(sy.factor(z)) for z in row] for row in M.tolist()],
        "full_determinant": str(full),
        "boundary_determinant": str(boundary),
        "harmonic_coefficients": list(map(str, vec)),
        "squared_norm": str(orth[0]),
        "quadratic_squared_norm": str(2 * d),
        "ratio": str(norm),
        "first_rank": low,
        "first_matrix": [[str(z) for z in row] for row in M.subs(n, low).tolist()],
        "first_harmonic_coefficients": [str(z.subs(n, low)) for z in vec],
        "first_ratio": str(norm.subs(n, low)),
    }
