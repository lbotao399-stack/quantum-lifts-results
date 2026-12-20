"""Independent first-page dimensions from auxiliary spin multiplicities."""

from spectrum import c, product, cache, Counter, factorial, json, defaultdict
import sys


def allowed(t):
    return 2 * sum(t) + sum(t[3:]) <= 36 and (len(t) <= 3 or t[3] <= 2)


@cache
def hd(t, d):
    q = []
    u = t + (0,)
    for b in product(
        range(d + 1), *(range(min(d, i - j) + 1) for i, j in zip(u, u[1:]))
    ):
        if sum(b) != d:
            continue
        v = tuple(x + y for x, y in zip(u, b) if x + y)
        if allowed(v):
            q.append(v)
    return tuple(q)


@cache
def spin(t):
    if len(t) > 3:
        return ()
    x, y, z = t + (0,) * (3 - len(t))
    m = Counter()
    for i in range(y, x + 1):
        for j in range(z, y + 1):
            for k in range(j, i + 1):
                m[k - (x + y + z - i - j)] += 1
    return tuple((i, m[i] - m[i + 1]) for i in range(sum(t) + 1) if m[i] != m[i + 1])


params = {"A": (1, 0), "B": (0, 1), "D": (0, 1), "C": (-1, 2), "L": (0, 0)}


def types(k):
    return "ABDC" + ("L" if k % 2 == 0 else "")


def names():
    return [(k, s) for k in range(1, 8) for s in types(k) if 0 < k - params[s][0] <= 6]


def jaux(k, s):
    return int((s == "B") or (s == "A" and k % 2 == 1) or (s == "C" and k % 2 == 0))


def build(d, active):
    if d == 0:
        yield ()
        return
    for i, (k, s) in enumerate(active):
        cost = k - params[s][0]
        if cost > d:
            continue
        for v in build(d - cost, active[i:]):
            yield v + ((k, s),)


def paths(d, p=12):
    for v in build(d - p, names()):
        k = d - sum(i for i, j in v)
        assert k + sum(params[j][0] for i, j in v) == p
        yield k, sum(params[j][1] for i, j in v), tuple(reversed(v))


@cache
def strip(k, s, m):
    # factor of m identical copies using signed cycle index.
    v = jaux(k, s)
    data = Counter()
    for z in c.partitions(m):
        a = {0: 1}
        for r in z:
            b = Counter()
            for h, q in a.items():
                for e in range(-v, v + 1):
                    b[h + r * e] += q
            a = b
        den = factorial(m) // c.cen(z) * (-1) ** (params[s][1] * (m - len(z)))
        beta = {(): den * factorial(k) ** (m - len(z))}
        for r in z:
            b = Counter()
            for w, q in beta.items():
                for zz in c.partitions(k):
                    b[tuple(sorted(w + tuple(x * r for x in zz), reverse=True))] += (
                        q * factorial(k) // c.cen(zz)
                    )
            beta = b
        for j in range(v * m + 1):
            h = a[j] - a[j + 1]
            if h:
                for w, q in beta.items():
                    data[j, w] += q * h
    out = []
    for t in c.partitions(k * m):
        if not allowed(t):
            continue
        z = Counter()
        for (j, w), h in data.items():
            z[j] += h * c.character(t, w)
        for j, q in z.items():
            if q:
                d = factorial(k) ** m * factorial(m)
                assert q % d == 0
                out.append((t, j, q // d))
    return out


@cache
def lr(u, v):
    if not v:
        return ((u, 1),)
    if len(v) == 1:
        return tuple((w, 1) for w in hd(u, v[0]))
    import itertools

    def f(x):
        return tuple(sorted(x, reverse=True))

    out = Counter()
    rules = Counter()
    for p in itertools.permutations(range(len(v))):
        a = [v[i] - i + j for i, j in enumerate(p)]
        if min(a) < 0:
            continue
        rules[f([i for i in a if i])] += (-1) ** sum(
            j < k and y < x for j, x in enumerate(p) for k, y in enumerate(p)
        )
    for w, h in rules.items():
        if h:
            a = {u: h}
            for r in w:
                b = Counter()
                for q, y in a.items():
                    for t in hd(q, r):
                        b[t] += y
                a = b
            out.update(a)
    return tuple((t, n) for t, n in out.items() if n)


@cache
def contents(k, v):
    if not v:
        return {(t, j): n for t in c.partitions(k) if len(t) <= 3 for j, n in spin(t)}
    r, s = v[-1]
    m = v.count(v[-1])
    data = contents(k, v[:-m])
    add = strip(r, s, m)
    out = Counter()
    for (u, i), l in data.items():
        for q, j, n in add:
            for t, h in lr(u, q):
                for t2 in range(abs(i - j), i + j + 1):
                    out[t, t2] += l * n * h
    return out


e = {
    tuple(l["t"]): {p: x for p, q, x in l["dims"] if q == 0}
    for l in json.load(open("e1.json"))
}


def allcounts(d):
    r = Counter()
    for total in range(d - 11):
        for k, z, v in paths(d, 12 + total):
            m = Counter(
                (i % 2 + j)
                for i in range(total + 1)
                for j in range(0, i + 1, 2)
                if i % 2 + j <= i
            )
            for (t, i), h in contents(k, v).items():
                if m[i]:
                    r[t, z + total] += (-1) ** total * m[i] * h
    return r


if __name__ == "__main__":
    for d in range(12, 19):
        r = allcounts(d)
        print(
            d,
            sum(r.values()),
            sum(sum(v.values()) for t, v in e.items() if sum(t) == d),
        )
        a = [
            (t, p, h, e.get(t, {}).get(p, 0))
            for (t, p), h in r.items()
            if h != e.get(t, {}).get(p, 0)
        ]
        assert not a, a[:8]
        assert all(
            r[t, p] == h for t, v in e.items() if sum(t) == d for p, h in v.items()
        )
        contents.cache_clear()


@cache
def cyclic(d, q):
    from spectrum import stable

    z = stable(d - q, q, 1)
    m = Counter()
    for w in c.partitions(d):
        if not allowed(w):
            continue
        n = sum(v * c.character(w, t) for t, v in z.items())
        if n:
            m[w] = int(n)
    return m


def allr(h):
    x = defaultdict(Counter)
    for t, r in h.items():
        for i, n in enumerate(r):
            if not n:
                continue
            x[t][i, 0] += n
            for d in range(3, 19 - sum(t)):
                for q in range(1, d - 1):
                    for s, z in cyclic(d, q).items():
                        for u, a in lr(t, s):
                            x[u][i, q] += n * z * a
    return x


if __name__ == "__main__":
    A = allr({t: [v.get(i, 0) for i in range(sum(t) - 11)] for t, v in e.items()})
    B = {
        tuple(r["t"]): {(p, q): n for p, q, n in r["dims"]}
        for r in json.load(open("e1.json"))
    }
    assert all(dict(A[t]) == B.get(t, {}) for t in set(A) | set(B))
    print(
        "checked", sum(sum(v.values()) for v in A.values()), "including positive hooks"
    )
