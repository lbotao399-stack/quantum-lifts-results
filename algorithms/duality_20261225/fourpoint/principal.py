"""Compare the polar parts as products with any number of independent spectators."""

from fractions import Fraction as Q
from collections import Counter, defaultdict
from itertools import combinations
from math import isqrt


def pairs(n):
    for i in range(1, isqrt(n) + 1):
        if n % i == 0:
            yield i, n // i


def sparse(c):
    return tuple(sorted((s, v) for s, v in c.items() if v))


class Piece:
    # One branch in product form times a constant plus logarithmic derivatives.
    def __init__(self):
        self.c = Q(1)
        self.d = Q(0)
        self.f = Counter()
        self.log_terms = Counter()

    def put(self, a, b, t, n, v):
        # n powers of a*x+b*z+t with velocity v. x is twice a chosen colour.
        a, b, t, v = map(Q, (a, b, t, v))
        if a or b:
            u = b or a
            name = (a / u, b / u, t / u)
            self.f[name] += n
            self.log_terms[name] += n * v / u
            self.c *= u**n
        elif t:
            self.c *= t**n
            self.d += n * v / t

    def row(self):
        return (
            sparse(self.f),
            self.c * self.d,
            sparse({t: v * self.c for t, v in self.log_terms.items()}),
        )

    def poles(self):
        roots = set()
        for (a, b, t), n in self.f.items():
            if not b and (n or self.log_terms[a, b, t]):
                roots.add(-t)
            if b and not a and (n or self.log_terms[a, b, t]):
                roots.add(-2 * t)
        return sorted(roots)

    def principal(self, moving, x):
        # coefficient at twice the active colour x. Other colours are independent.
        c = self.c
        f = Counter()
        d = self.d
        log_terms = Counter()
        order = 0
        D = Q()
        L = Q()
        T = Counter()
        for (a, b, t), n in self.f.items():
            v = self.log_terms[a, b, t]
            if b:
                y = t + a * x
                f[y] += n
                log_terms[y] += v
                T[y] += a * n
                if moving:
                    continue
                assert not a and b == 1
                a = Q(1, 2)
            h = t + a * x
            if h:
                c *= h**n
                L += n * a / h
                d += v / h
            else:
                order += n
                c *= a**n
                D += v / a
        assert order >= -2
        assert sum(f.values()) == 0
        if order > 0:
            return
        if order == 0:
            if not D:
                return
            return sparse(f), Q(), c * D, ()
        if order == -2:
            assert not D and not sparse(log_terms)
            D = d
            d = Q()
        for y, n in T.items():
            log_terms[y] += D * n
        return (
            sparse(f),
            c * D,
            c * (d + L * D),
            sparse({y: n * c for y, n in log_terms.items()}),
        )


def actual(g, o, moving, tag, w):
    z = Piece()
    z.d = w[0]
    a = -Q(1, 2) if moving else Q(0)
    x = [Q(h, 2) for h in tag]
    v = list(w[1:]) if len(w) > 1 else [0] * len(x)

    def vv(a, t, d):
        for s in (1, -1):
            for h, n in [(0, 3), (2, 1), (1, -4)]:
                z.put(a, 0, t + s * h, n, d)

    for t, d in zip(x, v):
        for s in (1, -1):
            z.put(a, 0, t, 1 if g == "D" else 2, d)
            if g == "D":
                z.put(a, 0, t + s, 1, d)
            z.put(a, 0, t + s * Q(1, 2), -2, d)
            for b, c in [(0, a), (1, 0)] if moving else [(1, 0)]:
                z.put(a + s * c, s * b, t, 2, d)
                z.put(a + s * c, s * b, t - 1, -1, d)
                z.put(a + s * c, s * b, t + 1, -1, d)
        if o:
            vv(a, t, d)
    for i, j in combinations(range(len(x)), 2):
        for s in (1, -1):
            vv(a + s * a, x[i] + s * x[j], v[i] + s * v[j])
    if o:
        for s in (1, -1):
            z.put(0, 1, 0, 1, 0)
            z.put(0, 1, s, -1, 0)
    return z


def moving_branch(g, p, q):
    z = Piece()
    k = p * q
    h = p + q
    d = q - p
    z.c = Q(4 * k, h)
    z.d = -Q(h * h - 2 * k, k * k * (1 + (p == q)))
    b = -Q(h * d * d, 2 * k * k)
    i, j = (-p * b / d, q * b / d) if d else (Q(), Q())
    z.d -= b / h
    a = -Q(1, 2)
    z.put(-1, 0, h, 1, b)
    z.put(-1, 0, h + p, -1, b + i)
    z.put(-1, 0, h + q, -1, b + j)
    if g == "D":
        z.put(a, 0, h, 1, b)
    else:
        z.put(a, 0, p, 1, i)
        z.put(a, 0, q, 1, j)
        z.put(a, 0, 0, -1, 0)
    for s in (1, -1):
        for t, v, n in [(p, i, 1), (q, j, 1), (0, 0, -1), (h, b, -1)]:
            z.put(a, s, t, n, v)
    return z


def add(out, x, line, sign=1):
    if line is None:
        return
    f, D, d, log_terms = line
    y = out[x, f]
    y["double"] += D * sign
    y["single"] += d * sign
    for t, m in log_terms:
        y[t] += m * sign


def predicted(g, p, q):
    h = p + q
    d = q - p
    k = p * q
    j = 1 if g == "C" else 2
    z = Counter()
    w = Counter()
    for s in (1, -1):
        z[Q(s * d * j, 2)] += 1
        z[Q(s * h * j, 2)] -= 1
        w[Q(s * d * j, 2)] -= s * d * j * j
        w[Q(s * h * j, 2)] += Q(s * d * d * j * j, h)
    a = 1 + (p == q)
    return j * h, (
        sparse(z),
        -Q(2 * j * j * d * d, h * a),
        -Q(8 * k * j, h * h * a),
        sparse(w),
    )


def match(g, o, k, rows):
    mov, fix = rows
    delta = defaultdict(Counter)
    active = []
    fixed = []
    c = Q()
    for p, q in pairs(k) if not o else []:
        tag = tuple(sorted(2 * (i + j + 1) for i in range(p) for j in range(q)))
        w = mov.pop(tag)
        neg = tuple(-j for j in reversed(tag))
        v = mov.pop(neg)
        x = actual(g, o, True, tag, w)
        y = actual(g, o, True, neg, v)
        # mirror coordinate x -> -x
        other = Piece()
        other.c = y.c
        other.d = y.d
        for (i, j, t), n in y.f.items():
            u = 1 if j else -1
            other.f[-i / u, j, t / u] += n
            other.log_terms[-i / u, j, t / u] += y.log_terms[i, j, t] / u
            other.c *= Q(u) ** n
        assert x.row() == other.row(), (g, k, p, q, x.row(), other.row())
        a = moving_branch(g, p, q)
        assert x.row() == a.row(), (g, o, k, p, q, x.row(), a.row())
        active.append(x)
    assert not mov, mov
    for t, w in fix.items():
        x = actual(g, o, False, t, w)
        assert all(b and not a for a, b, z in x.f)
        c += x.c * x.d
        fixed.append(x)
    for x in active:
        for s in x.poles():
            if s < 0:
                raise ValueError(s)
            if not s:
                value = x.principal(True, s)
                if value:
                    assert not value[1]
            else:
                add(delta, s, x.principal(True, s))
    for x in fixed:
        for s in x.poles():
            if not s:
                value = x.principal(False, s)
                if value:
                    assert not value[1]
            if s > 0:
                add(delta, s, x.principal(False, s))
    charge = 2 * k + o if g == "C" else k
    if g == "C" or (g == "B" and k % 2 == 0):
        for p, q in pairs(charge if g == "C" else k // 2):
            s, line = predicted(g, p, q)
            add(delta, s, line, -1)
    rem = {
        a: dict([(k, v) for k, v in b.items() if v])
        for a, b in delta.items()
        if any(b.values())
    }
    assert not rem, (g, o, k, rem)
    linear = 2 * sum(z.c * z.d for z in active)
    print(
        g,
        charge,
        "rank",
        linear,
        "constant",
        c,
        "axial groups",
        len(delta),
        "ok",
        flush=True,
    )
    return linear, c
