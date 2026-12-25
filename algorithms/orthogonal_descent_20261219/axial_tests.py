"""Rational coefficient tests on the full terminal equations, see NINTH.md."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import comb, prod
from math import factorial as fac

LOW = False
edges = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))


def den(g):
    # normalized determinant pairing on a Gram monomial by differentiating det(B)^(s/2)
    z = Counter(g)
    return F(prod(fac(x) for x in z.values()), 2 ** sum(g.count(x) for x in "124"))


@cache
def grad(s):
    h = s // 2
    d = Counter({(): 1})
    for _ in range(h):
        a = Counter()
        for p in permutations(range(3)):
            k = tuple(str(edges.index(tuple(sorted((i, q))))) for i, q in enumerate(p))
            for u, x in d.items():
                a[tuple(sorted(u + k))] += x * sgn(p)
        d = a
    g = {"".join(u): x * den("".join(u)) for u, x in d.items()}
    z = sum(c * g["".join(u)] for u, c in d.items())
    return {k: v / z for k, v in g.items()}


def sgn(w):
    return (-1) ** sum(v > u for i, v in enumerate(w) for u in w[i + 1 :])


def seq(t):
    return tuple(i for i, n in enumerate(t) for _ in range(int(n)))


@cache
def tag(v):
    n = len(seq(v[1:]))
    return v[0] + str(n)


@cache
def wt(v):
    return 2 * int(tag(v)[1]) + {"T": 0, "L": 1, "M": 1, "K": 2}[v[0]] - 4


@cache
def weight(keys):
    return sum(wt(k) for k in keys)


@cache
def pair(a, b, limit=8):
    q = tuple(sorted(a + b))
    if weight(q) > limit:
        return None, 0
    if any(k[0] in "LM" for k in q) and len(set(k[0] for k in q if k[0] in "LM")) < sum(
        k[0] in "LM" for k in q
    ):
        return None, 0
    return q, (-1) ** sum(x[0] == "M" and y[0] == "L" for x in a for y in b)


zero = (0, ())


def plus(*args):
    c = Counter()
    for a in args:
        if type(a) in (int, F):
            c[zero] += a
        else:
            c.update(a)
    return {k: v for k, v in c.items() if v}


def mul1(a, b):
    if type(a) in (int, F):
        a = {zero: a}
    if type(b) in (int, F):
        b = {zero: b}
    c = Counter()
    for (j, x), v in a.items():
        if not v:
            continue
        f = weight(x)
        for (h, y), w in b.items():
            if h + j > (2 if LOW else 8) or not w or weight(y) + f > (8 if LOW else 4):
                continue
            if not LOW and (h + j > 4 and weight(y) + f):
                continue
            t, u = pair(x, y)
            if u:
                c[j + h, t] += v * w * u
    return {k: v for k, v in c.items() if v}


def mul(*args):
    a = 1
    for b in args:
        a = mul1(a, b)
    return a


def powers(a, n):
    z = [{zero: 1}]
    for k in range(n):
        z.append(mul1(z[-1], a))
    return z


def det(C, us):
    b = Counter()
    for p in permutations(us):
        b.update(mul(sgn(p), *(C[i, j] for i, j in zip(us, p))))
    return plus(b)


def momentlogs(data, N):
    l = defaultdict(Counter)
    for line in data.splitlines():
        j, mon, name, k, w = line.split()
        j = int(j)
        k = F(k)
        w = F(w)
        m = [] if mon == "-" else [mon[i : i + 3] for i in range(0, len(mon), 3)]
        g = [a for a in m if len(seq(a)) == 3]
        b = tuple("K" + a for a in m if len(seq(a)) % 2 == 0)
        d = len(m)
        q = j + sum(int(a[0]) for a in m)
        n = 3 * j + sum(len(seq(a)) for a in m)
        if not g:
            if name == "44":
                name = "33"
            if j == 7 and name == "00":
                l["12"][j, ()] += k / 2
            key = j, tuple(sorted(b))
            if weight(b) <= 8:
                l[name][key] += k
            if name in ["L", "D"]:
                if weight(b) <= 8:
                    l["T" + name][key] += N * (j + 1 - d) * k + w
                    f = 0 if name == "L" else 1
                    l["D" * f + "J"][key] += (q - 3 * f) * k
                    l["D" * f + "G"][key] += -(n - 2 * f) * k
                for i, x in enumerate(m):
                    t = tuple(sorted(b[:i] + b[i + 1 :] + ("T" + x,)))
                    if weight(t) <= 8:
                        l["T" + name][j, t] += k
        if len(g) == 1 and name[0] in "ab":
            for A in "LM":
                i = name[1:] or "3"
                l[("D" if name[0] == "b" else "") + A + i][
                    j, tuple(sorted(b + (A + g[0],)))
                ] += k
        if len(g) == 2 and name in ["L", "D"]:
            for i, a in enumerate(g):
                l["T" + name][j, tuple(sorted(b + ("L" + a, "M" + g[1 - i])))] -= k
    l["G"][zero] = 1
    return defaultdict(
        dict,
        {
            k: {(j, y): z for (j, y), z in v.items() if z and (LOW or weight(y) <= 4)}
            for k, v in l.items()
        },
    )


def prepare(data, p, low):
    global LOW
    LOW = low
    l = momentlogs(data, p + 12)
    C = {}
    D = {}
    for i, j in product(range(4), repeat=2):
        ij = str(min(i, j)) + str(max(i, j))
        C[i, j] = plus(l[ij], mul(-1, l["L" + str(i)], l["M" + str(j)]))
        D[i, j] = plus(
            l["D" + ij],
            mul(-1, l["DL" + str(i)], l["M" + str(j)]),
            mul(-1, l["L" + str(i)], l["DM" + str(j)]),
        )
    J = l["J"]
    DJ = l["DJ"]
    K = l["G"]
    # common exponential except the elementary bilinear
    Q = {k: v for k, v in l["TL"].items() if k[0] or weight(k[1])}
    E = 1
    t = 1
    for i in range(1, 9):
        t = mul(F(1, i), t, Q)
        E = plus(E, t)
    c3 = det(C, range(3))
    c4 = det(C, range(4))
    ds = plus(
        *(
            det({(a, b): v if a != i else D[a, b] for (a, b), v in C.items()}, range(3))
            for i in range(3)
        )
    )
    c2 = det(C, range(1, 3))
    P = mul(c3, E)
    Ps = mul(E, plus(ds, mul(l["TD"], c3)))
    Pa = mul(c4, E)
    # Exponential weights of the w and mixed t insertions.
    w = powers(J, 3)
    t = powers(mul(2, K), 6)
    Pg = mul(E, plus(mul({(0, ("T200",)): 1}, c3), mul(-2, c2)))

    def row(r, name):
        a = name.count("w")
        m = p - 3 - r - a - name.count("d") - name.count("a") - name.count("Z")
        assert 0 <= m <= 6
        wt = mul(F(1, fac(a) * fac(m)), w[a], t[m])
        if "s" in name:
            v = mul(wt, Ps)
            if m:
                v = plus(v, mul(F(2 * m, fac(m) * fac(a)), w[a], t[m - 1], l["DG"], P))
            if a:
                v = plus(v, mul(F(a, fac(m) * fac(a)), w[a - 1], DJ, t[m], P))
        elif "a" in name:
            v = mul(wt, Pa)
        elif "d" in name:
            v = mul(wt, l["D"], P)
        elif "G" in name:
            v = mul(wt, Pg)
        else:
            v = mul(wt, P)
        return v

    return row


def group(vs):
    return tuple(tag(a) for a in vs)


@cache
def match(u, lo=0):
    if not u:
        return ((),)
    a = u[0]
    o = []
    for b in sorted(set(u[1:])):
        if b < lo:
            continue
        r = list(u[1:])
        r.remove(b)
        for p in match(tuple(r), b if r and r[0] == a else 0):
            o.append(((a, b),) + p)
    return tuple(o)


@cache
def pairings(keys):
    labels = tuple(i for i, x in enumerate(keys) for _ in range(int(x[1])))
    return match(labels)


@cache
def evalgram(s, g):
    h = 3 * s // 2 - len(g)
    if h < 0:
        return 0
    q = grad(s)
    return F((-1) ** h, 2**h * fac(h)) * sum(
        comb(h, j) * q.get("".join(sorted(g + "0" * j + "4" * (h - j))), 0)
        for j in range(h + 1)
    )


@cache
def letters(w):
    return list(set(permutations(seq(w[1:]))))


@cache
def ix(a, b):
    return str(edges.index(tuple(sorted((a, b)))))


@cache
def project(s, vs):
    # Average over permutations of each symmetric label and repeated factors.
    f = tuple(a for a in vs if tag(a) != "T2")
    g = "".join(ix(*seq(a[1:])) for a in vs if tag(a) == "T2")
    lab = group(f)
    graph = pairings(lab)
    rows = [0] * len(graph)
    size = 0
    for order in permutations(range(len(lab))):
        if tuple(lab[i] for i in order) != lab:
            continue
        for work in product(*(letters(f[i]) for i in order)):
            size += 1
            for i, G in enumerate(graph):
                u = [0] * len(lab)
                w = g
                for a, b in G:
                    j = work[a][u[a]]
                    u[a] += 1
                    k = work[b][u[b]]
                    u[b] += 1
                    w += ix(j, k)
                rows[i] += evalgram(s, w)
    return lab, tuple(F(x, size) for x in rows)


def evaluate(v, r):
    values = Counter()
    for (j, f), x in v.items():
        s = r - j
        if s not in ((6,) if LOW else (0, 2, 4)):
            continue
        if s < 4 and weight(f):
            continue
        if not x:
            continue
        key, y = project(s, f)
        for i, q in enumerate(y):
            values[s, key, i] += (-2) ** j * x * q
    return {k: z for k, z in values.items() if z}
