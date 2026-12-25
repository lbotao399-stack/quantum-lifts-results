"""Polarize the Sp(4) Pfaffian and take the compact highest projection."""

from conventions import PRIME as P
from slots import O, sg, coding, change
from functools import cache
from collections import Counter
from sp3_native import contents


def matchings(x):
    if not x:
        yield 1, ()
    else:
        for i, a in enumerate(x[1:]):
            for s, v in matchings(x[1 : i + 1] + x[i + 2 :]):
                yield (-1) ** i * s, ((x[0], a),) + v


@cache
def shapes(n, Y):
    u = Y - 2 * n - 2
    if u == 0:
        return ((2,) * (n + 1),)
    if u == 1:
        return ((3,) + (2,) * n,)
    if u == 2:
        return ((4,) + (2,) * n, (3, 3) + (2,) * (n - 1), (-2,) + (2,) * (n + 1))
    if u == 3:
        return (
            (5,) + (2,) * n,
            (4, 3) + (2,) * (n - 1),
            (3, 3, 3) + (2,) * (n - 2),
            (-2, 3) + (2,) * n,
            (-3,) + (2,) * (n + 1),
        )
    if u == 4:
        # A subset suffices for the last scalar lower bound.
        return ((-4,) + (2,) * 5, (6, 2, 2, 2, 2), (4, 4, 2, 2, 2))
    raise ValueError(u)


def arrangements(n, Y, k):
    sh = shapes(n, Y)[k]
    groups = []
    closed = []
    off = 0
    for m in sorted(sh, key=lambda x: 0 if x < 0 else -x):
        g = tuple(range(off, off + abs(m)))
        off += abs(m)
        (groups if m > 0 else closed).append(g)
    return groups, closed


def connections(n, Y, k):
    groups, closed = arrangements(n, Y, k)
    for s, v in matchings(tuple(range(2 * n + 2))):
        out = []
        seen = set()
        p = dict(v)
        p.update((j, i) for i, j in v)
        for i, t in enumerate(groups):
            if i in seen:
                continue
            here = 2 * i
            z = ()
            while here // 2 not in seen:
                j = here // 2
                seen.add(j)
                t = groups[j]
                if here % 2:
                    t = t[::-1]
                    s *= (-1) ** (len(t) - 1)
                z += t
                end = here ^ 1
                here = p[end]
                if end > here:
                    s *= -1
            assert here == 2 * i
            out.append(z)
        yield s, out + closed


@cache
def canon_path(t):
    m = sum(O[l] for l in t)
    z = sg(len(t) + m * (m - 1) // 2)
    if t == t[::-1] and z == -1:
        return 0, t
    return (1, t) if t <= t[::-1] else (z, t[::-1])


def pack(v):
    # The uncut scalar loop is distinguished by an initial zero.
    f = 1
    out = []
    r = []
    for w in v:
        if w[0]:
            s, y = canon_path(w)
        else:
            s, y = canon_path(w[1:])
            y = b"\0" + y
        if not s:
            return 0, ()
        f *= s
        if sum(O[i] for i in y if i) % 2:
            if y in r:
                return 0, ()
            f *= sg(sum(x > y for x in r))
            r.append(y)
        out.append(y)
    return f, tuple(sorted(out))


@cache
def blocks(u, r):
    if not r:
        return ((b"", u),)
    z = []
    for i in range(len(u)):
        if i and u[i - 1] == u[i]:
            continue
        for s, t in blocks(u[:i] + u[i + 1 :], r - 1):
            z.append((u[i : i + 1] + s, t))
    return z


def atoms(w, Y, n=4):
    kinds = shapes(n, Y)

    def visit(u, k, a):
        if not k:
            if pack(a)[0]:
                yield tuple(sorted(a))
            return
        r = k[0]
        for v, b in blocks(u, abs(r)):
            if v > v[::-1] or not canon_path(v)[0]:
                continue
            if r < 0:
                v = b"\0" + v
            if a and a[-1][0] and len(a[-1]) == r and a[-1] > v:
                continue
            yield from visit(b, k[1:], a + (v,))

    for c in contents(w, Y):
        for k in kinds:
            yield from visit(bytes(sorted(map(coding, c))), k, ())


@cache
def move(v, i, j):
    h = Counter()
    for a, t in enumerate(v):
        for b, l in enumerate(t):
            if not l:
                continue
            c, x = change(l, i, j)
            if not c:
                continue
            s, w = pack(v[:a] + (t[:b] + bytes([x]) + t[b + 1 :],) + v[a + 1 :])
            if s:
                h[w] += s * c
    return [(w, n) for w, n in h.items() if n]


def act(z, i, j):
    h = Counter()
    for v, n in z.items():
        for w, m in move(v, i, j):
            h[w] += n * m
    return {v: n % P for v, n in h.items() if n % P}


def proj(v, w):
    a = {v: 1}
    h = w[2:] + w[:2]
    for i, j, x in ((3, 4, 2), (1, 2, 2), (0, 2, 3), (0, 1, 2)):
        out = Counter(a)
        z = a
        k = 0
        n = 1
        while z:
            k += 1
            z = act(z, i, j)
            if not z:
                break
            c = z
            n = -n * pow(k * (h[i] - h[j] + x + k - 1), -1, P) % P
            for _ in range(k):
                c = act(c, j, i)
            for t, r in c.items():
                out[t] += n * r
        a = {t: r % P for t, r in out.items() if r % P}
        if not a:
            return a
    assert not act(a, 3, 4) and not act(a, 1, 2) and not act(a, 0, 1)
    return a


def flattened(a, z, n=4):
    # x all dots; trivial interchange includes sign for moving odd component fields.
    cycles = [w[1:] for w in a if w[0] == 0]
    v = sorted([w for w in a if w[0]], key=len, reverse=True)
    kind = shapes(n, z).index(tuple(-len(t) for t in cycles) + tuple(map(len, v)))
    f = []
    order = sorted(range(len(a)), key=lambda i: -len(a[i]) if a[i][0] else 0)
    assert [a[i].lstrip(b"\0") for i in order] == v + cycles
    for i in order:
        f.extend(k for k in a[i] if k)
    indices = [
        k
        for i in order
        for k in range(
            sum(len(s.lstrip(b"\0")) for s in a[:i]),
            sum(len(s.lstrip(b"\0")) for s in a[: i + 1]),
        )
    ]
    inv = [indices[i] for i in range(z) if O[f[i]]]
    s = sg(sum(i > j for k, i in enumerate(inv) for j in inv[k + 1 :]))
    return kind, s, f


def emit(h, a, Y, n=4):
    print(n, Y, len(a), len(shapes(n, Y)), file=h)
    for k in range(len(shapes(n, Y))):
        rows = list(connections(n, Y, k))
        print(len(rows), file=h)
        for c, tr in rows:
            print(c, len(tr), *[len(v) for v in tr], *sum(tr, ()), file=h)
    for x in a:
        k, s, f = flattened(x, Y, n)
        print(k, s, *f, file=h)
