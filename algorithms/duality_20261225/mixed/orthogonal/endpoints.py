"""Transpose the two selected sites. Check the overlap on distinct even endpoint tokens."""

from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from section import B, combine, sign
from words import rec
from overlap import part, only_join, rho, specialize


def contract(Y):
    A = B
    assert not A.sp
    z = Counter()
    for v, g in Y.items():
        w0, e, o = A.fields(v)
        assert all(len(h) == 1 for h in w0)
        ordinary = {k for a in e for k in a}
        link = {u: v for a, b in e for u, v in [(a, b), (b, a)]}

        def piece(f, h):
            if f in ordinary or h in ordinary or f == h:
                return 0
            if cap[f] + cap[h] != 3:
                return 0
            j = f if cap[f] >= 2 else h
            return sign(seq.index(j) + cap[f]) * (1 if cap[f] >= 2 else -1)

        cap = dict(o)
        seq = [u for u, a0 in o if a0 >= 2]
        for i, t in enumerate(w0):
            for j, u in enumerate(w0):
                if i == j or (t, u) != (("x",), ("x",)):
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
                            new, edges, labels, [s for s, v0 in labels if v0 >= 2]
                        )
                        z[out] += z0 * m * g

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
                            emit(
                                (-1 if (b, c) in e else 1) * piece(k, d),
                                k,
                                d,
                                [(1, other)],
                            )
    return A.reduce(z)


def cas(p):
    # The open cap Casimir vanishes on the invariant projector.
    z = Counter()
    for v, g in p.items():
        w, e, o = B.fields(v)
        cap = dict(o)
        seq = [j for j, q in enumerate(w) if q == ("x",)]
        for b, c in e:
            if b // 2 not in seq or c // 2 not in seq:
                continue
            a, d = b ^ 1, c ^ 1

            def emit(m, r, h):
                if not m:
                    return
                verts = [a, d] + [k for k in range(2 * len(w)) if k // 2 not in seq]
                lab = {k: q for q, k in enumerate(verts)}
                new = [("a", "b", "c")] + [v for k, v in enumerate(w) if k not in seq]
                edges = [(lab[s], lab[t]) for s, t in e if s != b]
                labels = [
                    (lab[s], cap[r if s == h else h if s == r else s]) for s, t in o
                ]
                out, z0 = B.project(new, edges, labels, [])
                z[out] += z0 * m * g

            for j in [a, d]:
                if j not in cap:
                    continue
                emit((1 if j == a else -1) * (len(o) // 2 - 2), j, j)
                for k in cap:
                    if j != k:
                        emit((-1 if j == a else 1), j, k)
    return B.reduce(z)


def split(Z):
    raw = Counter()
    a = defaultdict(Counter)
    for w, c in Z.items():
        mult = [q for j, t, b in w for q in t if len(q) > 1]
        if mult == [("a", "b", "c")]:
            raw[w] += c
            continue
        (h,) = [i for u in mult for i in u if i not in "abc"]
        a[h][w] += c
    for h, v in a.items():
        s = specialize(B, v, {h: "a"})
        ns = Counter()
        for w, c in s.items():
            assert [p for i, t, j in w for p in t if len(p) > 1] == [("a", "b", "c")]
            u = tuple(
                (i, tuple((h,) if p == ("a",) else p for p in t), j) for i, t, j in w
            )
            ns[u] += c
        raw.update(B.reduce(ns))
    return B.reduce(raw), a


def kk(V):
    # Apply the contraction after the cut. Each old cap becomes the token of its new partner.
    z = Counter()
    for v, g in V.items():
        w, e, o = B.fields(v)
        cap = dict(o)
        act = [j for j, q in enumerate(w) if q == ("x",)]
        for i, j in permutations(act):
            for b, c in product([2 * i, 2 * i + 1], [2 * j, 2 * j + 1]):
                a, d = b ^ 1, c ^ 1
                verts = [a, d] + [k for k in range(2 * len(w)) if k // 2 not in act]
                lab = {k: q for q, k in enumerate(verts)}
                new = [("a", "b", "c")] + [v for k, v in enumerate(w) if k not in act]
                for step, (u, h) in enumerate(e):
                    for r, t, m in [(u, h, 1), (h, u, -1)]:

                        def run(k, coeff, extra):
                            if k not in cap:
                                return
                            ed = [
                                (lab[s], lab[f])
                                for y, (s, f) in enumerate(e)
                                if y != step and s not in (b, c)
                            ]
                            ed.extend((lab[s], lab[f]) for s, f in extra)
                            labels = [(lab[t if s == k else s], q) for s, q in o]
                            out, z0 = B.project(new, ed, labels, [])
                            z[out] += z0 * m * coeff * g

                        if r == b:
                            run(c, 1, [])
                        if r == c:
                            run(b, 1, [])
                        if (b, c) in e or (c, b) in e:
                            s = -1 if (b, c) in e else 1
                            if r == d:
                                for k in cap:
                                    run(k, s, [(d, k)])
                            elif d in cap and r not in (b, c):
                                run(d, s, [(d, r)])
    return B.reduce(z)


def total(p):
    q = B.dual(p, "x", "x")
    d = only_join(B, p, {"x"})
    z = only_join(B, q, {"a", "b", "c"})
    R = rho(B, d)
    L = kk(p)
    C = cas(p)
    return combine([z, *R, L, C], [3, 2, 1, 1, 2, -1, 2, 3, -3, -3])


def check(letters=15):
    global B
    from words import Edge

    B0 = B
    B = Edge(False)
    B.odd = lambda n: 0
    n = 0
    count = 0
    from math import comb

    profiles = {15: 16, 17: 45}[letters]
    for j in range((letters - 10) // 2 + 1):
        for m in range(j * 2, letters - 9):
            for r in part(m, j, m):
                if r and r[-1] < 2:
                    continue
                for seq in part(letters - m, 10, letters):
                    names = tuple("defghijklmnopqrst"[:letters])
                    table = {}
                    cnt = 0
                    for f, h in combinations(names, 2):
                        u = []
                        k = 0
                        for s in r:
                            u.append(
                                rec(
                                    -1,
                                    [
                                        "x" if v in (f, h) else v
                                        for v in names[k : k + s]
                                    ],
                                    -1,
                                )
                            )
                            k += s
                        for step, s in enumerate(seq):
                            u.append(
                                rec(
                                    2 * step,
                                    [
                                        "x" if v in (f, h) else v
                                        for v in names[k : k + s]
                                    ],
                                    2 * step + 1,
                                )
                            )
                            k += s
                        p = B.reduce({tuple(u): 1})
                        w, a = split(total(p))
                        assert not w, (r, seq, f, h, len(w), next(iter(w.items())))
                        for z in names:
                            if z in (f, h):
                                continue
                            key = tuple(sorted((f, h, z)))
                            W = specialize(B, a[z], {z: "z"})
                            assert table.setdefault(key, W) == W, (
                                r,
                                seq,
                                f,
                                h,
                                z,
                                len(W),
                                len(table[key]),
                            )
                        cnt += sum(map(len, a.values()))
                        n += 1
                    assert len(table) == comb(letters, 3)
                    count += cnt
    B = B0
    assert n == profiles * comb(letters, 2)
    print(
        "overlap",
        n,
        "spectator tests",
        profiles * comb(letters, 3),
        "ordered terms",
        count,
        flush=True,
    )
