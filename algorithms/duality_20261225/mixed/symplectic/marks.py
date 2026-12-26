"""Transfer the dual trace polynomial through the one- and two-pair complexes."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, permutations
from math import factorial
from functools import cache
from words import shuf, sign
from cycles import deg, parts, combine, solve
import symbols as raw
import bar
import crossing as cross


@cache
def word(n):
    return tuple(j for j, m in enumerate(parts(n)) for i in range(m))


@cache
def symto(n, k):
    assert sum(k) == deg(n)
    T = Counter()
    for p in permutations(word(n)):
        u = []
        m = 0
        for j in k:
            u.append(sum(16**i for i in p[m : m + j]))
            m += j
        T[tuple(u)] += 1
    return tuple((x, F(y, factorial(deg(n)))) for x, y in T.items())


@cache
def marked(n):
    z = Counter()
    k = deg(n)
    assert k > 0 and k % 2 == 0
    z[(("L", n),)] = 1
    for q in range(1, k // 2 + 1):
        for seq in product(range(2, k + 1, 2), repeat=q):
            if sum(seq) != k:
                continue
            for v, h in symto(n, seq):
                z[tuple(sorted(("A", r) for r in v))] += h * F(k, q)
    return tuple(z.items())


def multiply(a, b, limit=5):
    z = Counter()
    for step, c in a.items():
        for r, f in b:
            v = step + r
            if sum(1 for i, x in v if i == "A") <= limit:
                z[tuple(sorted(v))] += c * f
    return z


@cache
def mk(x):
    return marked(sum(16**i for i in raw.unpack(x)[0]))


@cache
def rest(x):
    z = {(): 1}
    for a in x:
        z = multiply(z, mk(a))
    return tuple((w, c) for w, c in z.items() if c)


def split(a):
    return tuple(q for q in a if q >= 4096), tuple(q for q in a if q < 4096)


def top(P):
    z = Counter()
    for w, c in P.items():
        pos, s = split(w)
        for a, d in rest(s):
            if sum(t == "A" for t, _ in a) == 5:
                z[pos, a] += c * d
    z = {w: c for w, c in z.items() if c}
    assert not z


@cache
def sig(v):
    return sum(bar.parity(j) for j in v) % 2


def odd(f):
    return (f[0] + sig(f[1]) + f[2]) % 2


@cache
def canon(t):
    a, w, b = t
    r = b, w[::-1], a
    n = sum(bar.parity(i) for i in w) + a + b
    i = sign(len(w) + n * (n - 1) // 2)
    return (r, i) if t > r else (t, 1 if t < r or i == 1 else 0)


@cache
def mon(w):
    a = []
    z = 1
    oddset = []
    for f in w:
        q, d = canon(f)
        if not d:
            return (), 0
        a.append(q)
        z *= d
        if odd(q):
            oddset.append(q)
    if len(set(oddset)) != len(oddset):
        return (), 0
    return tuple(sorted(a)), z * shuf(oddset)


def clean(z):
    return {v: c for v, c in z.items() if c}


def plus(z, w, c):
    if c:
        a, s = mon(w)
        if s:
            z[a] += c * s


def plusg(z, w, c, g):
    a, s = mon(w)
    if c * s:
        z[g, a] += c * s


def join(r):
    z = Counter()
    for (t, w), c in r.items():
        for i, (a, v, b) in enumerate(w):
            for u, f in bar.joined(v):
                plusg(z, w[:i] + ((a, u, b),) + w[i + 1 :], c * sign(a) * f, t)
            if odd(w[i]):
                c = -c
    return clean(z)


def delta(r):
    z = Counter()
    for (t, w), c in r.items():
        for j, (a, v, b) in enumerate(w):
            if not a:
                plusg(z, w[:j] + ((1, v, b),) + w[j + 1 :], -c, t - 1)
            if not b:
                plusg(
                    z, w[:j] + ((a, v, 1),) + w[j + 1 :], -c * sign(a + sig(v)), t - 1
                )
            for i in range(1, len(v)):
                for x in [0, 1]:
                    f = c * sign(a + sig(v[:i]))
                    plusg(
                        z, w[:j] + ((a, v[:i], x), (1 - x, v[i:], b)) + w[j + 1 :], f, t
                    )
            if odd(w[j]):
                c = -c
    return clean(z)


@cache
def ros(x):
    a, b = raw.unpack(x)
    return tuple(1 << i for i in a) + tuple(sum(1 << i for i in v) for v in b)


@cache
def ma(x):  # symmetric mark one positive circle
    tokens = ros(x)
    n = len(tokens)
    sg = shuf([a for a in tokens if bar.parity(a)])
    z = Counter()
    for v in permutations(tokens):
        s = sg * shuf([a for a in v if bar.parity(a)])
        plusg(z, ((0, v, 0),), F(n * s, factorial(n)), 1)
        if n == 4:
            plusg(z, ((0, v[:2], 0), (0, v[2:], 0)), F(n * s, 2 * factorial(n)), 2)
    return clean(z)


@cache
def liftA(k):
    # lift graded symmetric A word with at least 1 double
    d = Counter()
    for v in permutations(k):
        d[v] += shuf([a for a in v if bar.parity(a)])
    assert not bar.d(d)
    e = bar.fill(d)
    assert bar.d(e) == d
    return tuple((u, F(c, factorial(len(k)))) for u, c in e.items() if c)


def lift0(x):
    tokens = ros(x)
    n = len(tokens)
    sg = shuf([a for a in tokens if bar.parity(a)])
    z = Counter()
    for v, c in liftA(tokens):
        plusg(z, ((0, v, 0),), sg * n * c, 1)
    if n == 4:
        for w in permutations(tokens):
            u, v = w[:2], w[2:]
            if not any(bar.parity(q) for q in u):
                continue
            # for a single active factor place it first; average the two choices when both active.
            s = sg * shuf([a for a in tuple(sorted(u)) + v if bar.parity(a)])
            r = F(n * s, factorial(n) * (1 + int(any(bar.parity(q) for q in v))))
            for b, c in liftA(tuple(sorted(u))):
                plusg(z, ((0, b, 0), (0, v, 0)), r * c, 2)
    return clean(z)


@cache
def pop(v):
    d, t, step = bar.h(v)
    m = bar.orb(v)
    return tuple(
        (u, F(d.get(u, 0) * len(m) - t, step)) for u in m if d.get(u, 0) * len(m) != t
    )


@cache
def tensor(w):
    # One double on a path of the product.
    (i,) = [i for i, f in enumerate(w) if sig(f[1])]
    a, v, b = w[i]
    z = Counter()
    for perm in permutations(range(len(w))):
        m = perm[: perm.index(i)]
        g = sign(a + sum(odd(q) for q in w[:i]))
        choices = []
        for j, (step, u, r) in enumerate(w):
            if j == i:
                choices.append(pop(u))
            elif j in m:
                p = bar.orb(u)
                choices.append(tuple((x, F(1, len(p))) for x in p))
            else:
                choices.append(((u, 1),))
        for f in product(*choices):
            c = F(g, factorial(len(w)))
            v = []
            for (step, _, r), (u, h) in zip(w, f):
                v.append((step, u, r))
                c *= h
            plus(z, tuple(v), c)
    return clean(z)


def lift1(u):
    z = Counter()
    for (t, w), c in u.items():
        for k, d in tensor(w).items():
            z[t, k] += c * d
    return clean(z)


def pos(z):
    return {u: -c for u, c in z.items() if u[0] > 0}


def sy(z):
    a = Counter()
    for (t, w), c in z.items():
        terms = []
        for i, u, j in w:
            assert not i and all(v.bit_count() == 1 for v in u)
            v = bar.togen("B" if j else "A", u)
            if not v:
                break
            terms.append(v)
        else:
            s = [v for v in terms if v[0] == "B"]
            if len(set(s)) == len(s):
                a[t, tuple(sorted(terms))] += c * shuf(s)
    return clean(a)


@cache
def process(x):
    q = len(raw.unpack(x)[1])
    M = ma(x)
    H = lift0(x)
    assert join(H) == M, (x, M, join(H))
    U = delta(H)
    V = pos(U)
    assert not join(V)
    if q == 2:
        K = lift1(V)
        assert join(K) == V, (x, len(V), len(join(K)))
        V = pos(delta(K))
        assert not join(V)
    else:
        K = {}
    R = sy(V)
    assert all(sum(i == "B" for i, b in w) == q for t, w in R)
    return R, H, U, K


def joinF(v, w):
    a = [n for k, n in v + w if k == "B"]
    if len(a) != len(set(a)):
        return (), 0
    return tuple(sorted(v + w)), shuf(a)


@cache
def rval(x):
    return tuple((t, w, c) for (t, w), c in process(x)[0].items())


@cache
def openF(p):
    if len(p) == 1:
        return rval(p[0])
    x, y = p
    z = Counter()
    for t, w, c in rval(x):
        for h, v, g in rval(y):
            u, s = joinF(w, v)
            if s:
                z[t + h, u] += s * c * g
    return tuple((t, w, c) for (t, w), c in z.items() if c)


@cache
def restN(s):
    z = defaultdict(list)
    for w, c in rest(s):
        t = sum(a == "A" for a, x in w)
        z[5 - t].append((w, c))
    return dict(z)


@cache
def scalarG(s):
    return {
        t: cross.cat(*(cross.scale(cross.ps(w), c) for w, c in v))
        for t, v in restN(s).items()
    }


def tmap(R):
    z = defaultdict(list)
    for (t, w), c in R.items():
        v = []
        for a, u, b in w:
            assert a == 0 and not sig(u)
            v.append(cross.raw("B" if b else "A", u))
        z[t].append(cross.scale(cross.mul(*v), c))
    return {t: y for t, v in z.items() if (y := cross.cat(*v))}


@cache
def imageG(x, h):
    return tmap(process(x)[h])


@cache
def gap(p):
    if len(p) == 1:
        return imageG(p[0], 3)
    x, y = p
    z = defaultdict(list)
    for t, a in imageG(x, 2).items():
        for u, b in imageG(y, 1).items():
            z[t + u].append(cross.mul(a, b))
    return {t: cross.cat(*v) for t, v in z.items()}


def run(P):
    z = Counter()
    hook = Counter()
    g = Counter()
    for i, (w, c) in enumerate(P.items()):
        p, s = split(w)
        scalar = restN(s)
        if len(p) == 2:
            x, y = p
            for a, b, f in [(x, y, 1), (y, x, -1)]:
                for t, r, d in rval(b):
                    for m, h in scalar.get(t, ()):
                        hook[a, tuple(sorted(r + m))] += c * d * h * f
        for t, r, d in openF(p):
            for m, h in scalar.get(t, ()):
                z[tuple(sorted(r + m))] += c * d * h
        S = scalarG(s)
        for t, v in gap(p).items():
            if t in S:
                cross.extend(g, c, S[t], v)
    return clean(z), clean(hook), clean(g)


def image(P):
    top(P)
    v, h, g = run(P)
    print(
        "one-pair terms", len(v), "hook coefficients", len(h), "two-pair terms", len(g)
    )
    assert not h
    x = solve(v)
    # The sign here absorbs a single overall minus from the boundary.
    z = cross.project(combine([g, cross.final(x)], [1, -1]))
    assert not cross.rise(z, 4) and not cross.rise(z, 8)
    return z
