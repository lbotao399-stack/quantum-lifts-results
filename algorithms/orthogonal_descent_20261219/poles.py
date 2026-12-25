"""Upper bounds in each Pfaffian degree by regularity on a corank-one slice."""

from math import factorial as fac

P = 1000003
from itertools import combinations, combinations_with_replacement, product
from collections import Counter
from functools import cache


# The two counters are twice the defect and the number of odd letters.
def types(e, m):
    # n scalar count, g gauginos per nonbasic coefficient
    species = [
        (n, g)
        for g in range(3)
        for n in range(4 - g, e + 3 - g % 2, 2)
        if 2 * n + g - 4 <= 2 * e
    ]

    def go(i, r, b, tr):
        if not r:
            yield tuple(tr)
            return
        if i == len(species):
            return
        n, g = species[i]
        cost = 2 * n + g - 4
        for k in range(min(r // cost, (2 * m - b) // g if g else e) + 1):
            yield from go(i + 1, r - k * cost, b + k * g, tr + [(n, g)] * k)

    yield from go(0, 2 * e, 0, [])


@cache
def symN(n, g, k):
    pairs = [
        (i, j, n - i - j, d)
        for i in range(n + 1)
        for j in range(n + 1 - i)
        for d in ((-1, 1) if g == 1 else (0,))
    ]
    method = combinations if g == 1 else combinations_with_replacement
    return Counter(tuple(map(sum, zip(*t))) for t in method(pairs, k))


@cache
def singlet(t):
    # Weyl denominator extraction. Odd variables use exterior powers.
    # x,y,z are scalar weights, u is the dotted-plus minus dotted-minus weight.
    cnt = Counter({(0, 0, 0, 0): 1})
    for (n, g), num in Counter(t).items():
        d = Counter()
        for (x, y, z, u), a in cnt.items():
            for (i, j, k, v), b in symN(n, g, num).items():
                d[(x + i, y + j, z + k, u + v)] += a * b
        cnt = d
    out = {}
    n = sum(x for x, g in t)
    for x in range(n + 1):
        for y in range(0, min(x, n - x) + 1):
            z = n - x - y
            if z > y or not x % 2 == y % 2 == z % 2:
                continue

            def check(i, j, k):
                return cnt[i, j, k, 0] - cnt[i, j, k, 2]

            c = (
                check(x, y, z)
                - check(x + 1, y - 1, z)
                - check(x, y + 1, z - 1)
                + check(x + 2, y - 1, z - 1)
                + check(x + 1, y + 1, z - 2)
                - check(x + 2, y, z - 2)
            )
            if c:
                out[(x, y, z)] = c
    return out


def add(a, b):
    out = a.copy()
    for k, x in b.items():
        v = (out.get(k, 0) + x) % P
        if v:
            out[k] = v
        else:
            out.pop(k, None)
    return out


def scale(a, b):
    return {k: v * b % P for k, v in a.items() if v * b % P}


def insert(basis, col):
    while col:
        j = min(col)
        if j in basis:
            col = add(col, scale(basis[j], -col[j]))
        else:
            basis[j] = scale(col, pow(col[j], -1, P))
            return True
    return False


# Formal graded commutative monomials, odd variables negative
items = {}


def sym(name, odd=False):
    if name not in items:
        items[name] = (len(items) + 1) * (-1 if odd else 1)
    return items[name]


alpha, beta, L, M = [sym(z, 1) for z in ("a", "b", "L", "M")]
H = sym("h")


def normal(w):
    f = [x for x in w if x < 0]
    if len(set(f)) < len(f):
        return (), 0
    return tuple(sorted(w)), (-1) ** sum(
        a > b for i, a in enumerate(f) for b in f[i + 1 :]
    )


def poly(*w):
    k, c = normal(w)
    return {k: c} if c else {}


def mul(a, b):
    out = Counter()
    for w, x in a.items():
        for v, y in b.items():
            key, c = normal(w + v)
            if c:
                out[key] += x * y * c
    return scale(out, 1)


def ipow(a, n):
    b = {(): 1}
    for _ in range(n):
        b = mul(b, a)
    return b


def dots(g):
    return (L,) * (g & 1) + (M,) * (g >> 1)


def mult(n):
    return fac(sum(n)) // fac(n[0]) // fac(n[1]) // fac(n[2])


def variable(n, g):
    return sym(("Q", *n, g), len(dots(g)) % 2)


T = sym("t")


def uniform(n, stem):
    out = {}
    for g in range(4):
        k = n - len(dots(g))
        if k < 0:
            continue
        v = T if n == 2 and g == 3 else sym((stem, k, g), len(dots(g)) % 2)
        out = add(out, poly(v, *dots(g)))
    return out


D = uniform(2, "d")
F = uniform(3, "f")
shift = add(poly(alpha, L), poly(beta, M))
null = add(mul(add(poly(H), shift), F), scale(mul(D, D), -1))


def split(A):
    # mark all exterior L,M on the right
    for w, x in A.items():
        d = tuple(y for y in (L, M) if y in w)
        u = tuple(y for y in w if y not in (L, M))
        assert normal(u + d)[0] == w
        yield d, u, x * normal(u + d)[1]


@cache
def expansion(ell, y, z, g):
    # Specialization along the null scalar direction of the linear term.
    # All non-null coefficients and lengths >=6 can be freely prescribed.
    if not y + z and ell in (2, 4):
        A = D if ell == 2 else null
    else:
        A = {}
        for q in range(4):
            n = (ell - y - z - len(dots(q)), y, z)
            if n[0] >= 0:
                A = add(A, scale(poly(variable(n, q), *dots(q)), mult(n)))
    # collect each pole exponent, keeping the two shift variables
    out = {}
    for d, w, c in split(A):
        k = ell - y - z - len(d)
        u = mul(poly(*w), mul(ipow(add({(): 1}, scale(shift, -1)), k), poly(*d)))
        for marks, term, t in split(u):
            if marks != dots(g):
                continue
            key = k - term.count(H), tuple(v for v in term if v != H)
            out[key] = out.get(key, 0) + c * t
    den = mult((ell - y - z - len(dots(g)), y, z))
    return scale(out, pow(den, -1, P))


def expand(x):
    if x == T:
        return expansion(2, 0, 0, 3)
    tag, i, j, k, g = next(k for k, v in items.items() if v == x)
    return expansion(i + j + k + len(dots(g)), j, k, g)


@cache
def link(x):
    return expand(x)


def high(w, r):
    # Keep the poles of the normalized monomial after multiplication by
    # det(X)^(r+2). Keep both exterior translations throughout.
    todo = [link(x) for x in w]
    n = sum(max([k for k, u in t] + [0]) for t in todo)
    if n <= r + 2:
        return {}
    a = {(0, ()): 1}
    for t in todo:
        n -= max([k for k, u in t] + [0])
        nxt = Counter()
        for (i, u), y in a.items():
            for (k, v), z in t.items():
                if i + k + n <= r + 2:
                    continue
                key, c = normal(u + v)
                if c:
                    nxt[(i + k, key)] += y * z * c
        a = scale(nxt, 1)
    return a


# Loop and multiedge enumeration with symmetric scalar slots at each vertex.
def match(t, lo=0):
    if not t:
        yield ()
        return
    u = t[0]
    for v in sorted(set(t[1:])):
        if v < lo:
            continue
        rest = list(t[1:])
        rest.remove(v)
        for tail in match(rest, v if rest and rest[0] == u else 0):
            yield ((u, v),) + tail


def graphs(t):
    nt = tuple(i for i, (n, g) in enumerate(t) for j in range(n))
    ot = tuple(i for i, (n, g) in enumerate(t) if g == 1)
    for g in match(nt):
        # symmetric slots at each tensor
        sums = Counter()
        for ix in product(range(3), repeat=len(g)):
            z = [[0, 0, 0] for _ in t]
            for v, (i, j) in zip(ix, g):
                z[i][v] += 1
                z[j][v] += 1
            sums[tuple(map(tuple, z))] += 1
        for e in match(ot):
            out = Counter()
            for u in product((0, 1), repeat=len(e)):
                signs = [3 if g == 2 else 0 for n, g in t]
                for bit, (a, b) in zip(u, e):
                    signs[a] = 1 + bit
                    signs[b] = 2 - bit
                for k, v in sums.items():
                    w, c = normal(tuple(variable(n, l) for n, l in zip(k, signs)))
                    if c:
                        out[w] += c * v * (-1) ** sum(u)
            yield scale(out, 1)


@cache
def basis(t):
    # Take a modular minor with as many columns as the characteristic-zero
    # character dimension. These polynomial combinations lift over Z_(P).
    dim = sum(singlet(t).values())
    d = {}
    if dim:
        for g in graphs(t):
            insert(d, g)
            if len(d) == dim:
                break
    assert len(d) == dim, (len(d), t, dim)
    return list(d.values())


def solve(r, m, e):
    B = {}
    cols = 0
    for t in types(e, m):
        bb = sum(g for n, g in t) // 2
        for graph in basis(t):
            cols += 1
            col = {}
            for w, c in graph.items():
                z = w + (T,) * (m - bb)
                col = add(col, scale(high(z, r), c))
            insert(B, col)
    return cols, len(B), cols - len(B)
