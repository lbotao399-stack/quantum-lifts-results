"""Oriented trace words and the two selected endpoint operations."""

from itertools import product
from functools import cache
from collections import Counter


def sign(n):
    return -1 if n & 1 else 1


def shuf(seq):
    return sign(sum(y < x for i, x in enumerate(seq) for y in seq[i + 1 :]))


def par(w):
    return len(w) - 1


def word(x):
    return tuple((i,) for i in x)


def rec(a, w, b):
    return (a, word(w), b)


def sgnseq(seq):
    return sign(sum(k * step for i, k in enumerate(seq) for step in seq[:i]))


class Edge:
    def __init__(self, sp=True):
        self.sp = sp
        self.eps = 1 if sp else -1
        self.dim = 8 if sp else 9
        self.odd = lambda i: int(i == 1) if sp else int(i >= 2)

    def parity(self, a):
        return (
            sum(map(par, a[1])) + (0 if a[0] < 0 else self.odd(a[0]) + self.odd(a[2]))
        ) % 2

    @cache
    def factor(self, f):
        a, w, b = f
        forms = {}

        def put(key, c):
            if forms.setdefault(key, c) != c:
                forms[key] = 0

        def run(u, r, v, coeff):
            if u >= 0:
                put((u, r, v), coeff)
                return
            for i in range(len(r)):
                put(
                    (-1, r[i:] + r[:i], -1),
                    coeff * sign(sum(map(par, r[:i])) * sum(map(par, r[i:]))),
                )

        run(a, w, b, 1)
        seq = list(map(par, w))
        if a >= 0:
            seq = [self.odd(a), *seq, self.odd(b)]
        rev = sign(len(w)) * (1 if self.sp or a < 0 else -1) * sgnseq(seq)
        run(b, w[::-1], a, rev)
        x = min(forms)
        return x, forms[x]

    @cache
    def canonical(self, v):
        c = 1
        r = []
        odd = []
        for f in v:
            b, k = self.factor(f)
            if not k:
                return (), 0
            c *= k
            r.append(b)
            if self.parity(b):
                odd.append(b)
        if len(odd) > len(set(odd)):
            return (), 0
        return tuple(sorted(r)), c * shuf(odd)

    def reduce(self, a):
        s = Counter()
        for x, v in a.items():
            if v:
                y, c = self.canonical(x)
                if c:
                    s[y] += v * c
        return {x: v for x, v in s.items() if v}

    def fields(self, v):
        packets = []
        cap = []
        edges = []
        for a, w, b in v:
            i = len(packets)
            n = len(w)
            if a >= 0:
                cap.append((2 * i, a))
            packets.extend(w)
            edges.extend((2 * j + 1, 2 * j + 2) for j in range(i, i + n - 1))
            if a >= 0:
                cap.append((2 * (i + n) - 1, b))
            else:
                edges.append((2 * (i + n) - 1, 2 * i))
        return packets, edges, cap

    def project(self, packets, edges, cap, initial):
        # Open endpoints keep their tensor order before attaching the odd letter.
        signs = 1
        adj = {}
        for u, v in edges:
            adj[u] = (v, 1)
            adj[v] = (u, self.eps)
        labels = dict(cap)
        seen = set()
        seq = []
        out = []

        def walk(i, cyclic):
            nonlocal signs
            a = -1
            if not cyclic:
                a = labels[i]
                if self.odd(a):
                    seq.append(i)
            w = []
            while True:
                j = i // 2
                if j in seen:
                    assert cyclic
                    out.append((-1, tuple(w), -1))
                    return
                seen.add(j)
                w.append(packets[j])
                if self.sp and i % 2:
                    signs *= -1
                if par(w[-1]) % 2:
                    seq.append(2 * len(packets) + j)
                end = i ^ 1
                if end in labels:
                    b = labels[end]
                    if self.odd(b):
                        seq.append(end)
                    out.append((a, tuple(w), b))
                    return
                i, s = adj[end]
                signs *= s

        for u, _ in cap:
            if u // 2 not in seen:
                walk(u, False)
        for j in range(len(packets)):
            if j not in seen:
                walk(2 * j, True)
        assert sorted(seq) == sorted(initial)
        signs *= shuf(seq) * shuf(initial)
        return tuple(out), signs

    def moves(self, edges, cap, i, j):
        pair = {u: v for a, b in edges for u, v in [(a, b), (b, a)]}
        for u in (2 * i, 2 * i + 1):
            for v in (2 * j, 2 * j + 1):
                yield 1, u, v
                if pair.get(u) != v:
                    continue
                yield self.dim, u, u
                for k in range(2 * len(edges) + len(cap)):
                    if k != u and k != v:
                        yield -1, u, k
                for k, label in cap:
                    yield -1, v, k

    def dual(self, V, left="x", right="y", gather=True):
        z = Counter()
        for v, c in V.items():
            w, edges, cap = self.fields(v)
            for i, a in enumerate(w):
                for j, b in enumerate(w):
                    if i == j or sorted([a, b]) != sorted([(left,), (right,)]):
                        continue
                    q = w[:]
                    q[i] = ("a",)
                    q[j] = ("b", "c")
                    for m, u, t in self.moves(edges, cap, i, j):

                        def r(x):
                            return t if x == u else u if x == t else x

                        ed = [(r(step), r(h)) for step, h in edges]
                        ca = [(r(h), n) for h, n in cap]
                        init = [2 * len(q) + j] + [h for h, n in ca if self.odd(n)]
                        f, s = self.project(q, ed, ca, init)
                        for e, a0, b0 in [
                            ("a", "b", "c"),
                            ("b", "a", "c"),
                            ("c", "a", "b"),
                        ]:

                            def switch(h):
                                return (
                                    (e,)
                                    if h == ("a",)
                                    else ((a0, b0) if h == ("b", "c") else h)
                                )

                            k = tuple(
                                (step, tuple(map(switch, p)), h) for step, p, h in f
                            )
                            z[k] += m * s * c * shuf((e, a0, b0))
        return self.reduce(z) if gather else z


def orig(A, v):
    pos = 0
    length = sum(len(w) for a, w, b in v)
    for a, w, b in v:
        if a >= 0 and A.odd(a):
            yield 2 * pos
        for packet in w:
            if par(packet) % 2:
                yield 2 * length + pos
            pos += 1
        if b >= 0 and A.odd(b):
            yield 2 * pos - 1


def cut(A, Y):
    assert A.sp
    z = Counter()
    for v, c in Y.items():
        w, e, o = A.fields(v)
        for j, (r, s) in enumerate(e):
            for p, t in [(r, s), (s, r)]:
                f, g = A.project(
                    w,
                    e[:j] + e[j + 1 :],
                    o + [(p, 0), (t, 1)],
                    [t] + [a0 for a0 in orig(A, v)],
                )
                z[f] += c * g
    return A.reduce(z)


def lift(A, Y, left="x", right="x"):
    assert A.sp
    z = Counter()
    for v, g in Y.items():
        w0, e, o = A.fields(v)
        assert all(len(h) == 1 for h in w0)
        ordinary = {k for a in e for k in a}
        link = {u: v for a, b in e for u, v in [(a, b), (b, a)]}

        def piece(f, h):
            if f in ordinary or h in ordinary or f == h:
                return 0
            if cap[f] == cap[h]:
                return 0
            j = f if cap[f] else h
            return sign(seq.index(j)) * (1 if cap[f] else -1)

        cap = dict(o)
        seq = [u for u, a0 in o if a0]
        for i, t in enumerate(w0):
            for j, u in enumerate(w0):
                if i == j or sorted([t, u]) != sorted([(left,), (right,)]):
                    continue
                for b, c in product([2 * i, 2 * i + 1], [2 * j, 2 * j + 1]):
                    a, d = b ^ 1, c ^ 1

                    def emit(m, r, h, extra):
                        if not m:
                            return
                        # remove slots b,c and merge the two selected letters.
                        verts = [a, d] + [
                            k for k in range(2 * len(w0)) if k // 2 not in (i, j)
                        ]
                        lab = {k: q for q, k in enumerate(verts)}
                        new = [("a", "b", "c")] + [
                            v for k, v in enumerate(w0) if k not in (i, j)
                        ]
                        edges = [
                            (lab[s], lab[t]) for s, t in e if s not in (b, c)
                        ] + extra
                        labels = [(lab[s], t) for s, t in o if s not in (r, h)]
                        out, z0 = A.project(
                            new, edges, labels, [s for s, v0 in labels if v0]
                        )
                        z[out] += z0 * m * g * sign(a + c)

                    emit(piece(b, c), b, c, [])
                    if link.get(b) == c and d in cap:
                        for k, _ in o:
                            if k == d:
                                continue
                            if k == a:
                                other = 0
                            else:
                                other = (
                                    2 + k - 2 * int(k // 2 > i) - 2 * int(k // 2 > j)
                                )
                            emit(piece(k, d), k, d, [(1, other)])
    return A.reduce(z)
