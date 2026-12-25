"""Quotient by genuine identities before passing a stable presentation upward."""

from collections import defaultdict
import numpy as np
from level35 import relations as r
from primaries.verify import c, shape as inv, code as name
import relproject

P = 251


def admissible(t, y, prior):
    if not 2 <= y <= sum(t):
        return False
    return t not in prior or prior[t]["stable"][y] > 0


targets = [(inv(s), 13) for s in ["HGG", "GFFB"]]


def walk(prior, goals=targets):
    todo = set(goals)
    count = 0
    while len(todo) != count:
        count = len(todo)
        for t, y in list(todo):
            for u in c.shapes(t):
                n = sum(t) - sum(u)
                if n not in (1, 2, 3) or not r.strip(u, t):
                    continue
                m = y - (n if n > 1 else 0)
                if admissible(u, m, prior):
                    todo.add((u, m))
    return sorted(todo, key=lambda b: (sum(b[0]), b))


def plan(z, prior, goals=targets, expected=(845, 14030, 334)):
    labels = {
        v.split()[0]: v
        for v in (z / "log").read_text().splitlines()
        if v and v[0].isupper()
    }
    todo = walk(prior, goals)
    cart = {}
    with open(z / "lower13", "w") as f:
        for t, y in todo:
            s = name(t)
            v = labels[s].split()
            d = {
                int(i.split(":")[0]): int(i.split(":")[1].split("/")[0]) for i in v[1:]
            }
            h = cart[t, y] = d.get(y, 0)
            if h:
                print(s, y, h, file=f)

    assert (len(todo), sum(cart.values()), max(cart.values())) == expected
    print("Cartan inputs", len(todo), sum(cart.values()), max(cart.values()))
    return todo, cart


def reduce_all(z, prior, todo, cart, control):
    witnessed = {}
    pairs = {}
    for line in (z / "maps13").read_text().splitlines():
        s, y, t, v, h, w, *coords = line.split()
        a, b = (inv(s), int(y)), (inv(t), int(v))
        assert (
            a in cart
            and b in cart
            and (a, b) not in pairs
            and (int(h), int(w)) == (cart[b], cart[a])
        )
        pairs[a, b] = np.array(coords, np.int64).reshape(cart[b], cart[a]) % P
    r.H = {}
    r.A = {}
    r.links = defaultdict(list)
    D = {}
    for b in todo:
        t, y = b
        stable = prior[t]["stable"][y] if t in prior else -1
        h = cart[b]
        parents = {}
        size = 0
        for a, w in r.H.items():
            s, m = a
            n = sum(t) - sum(s)
            if n in (1, 2, 3) and y == m + (0 if n == 1 else n) and r.strip(s, t):
                parents[a] = slice(size, size + w)
                size += w
                r.links[a, n].append(b)
        if h == stable:
            for a in parents:
                if (a, b) in pairs:
                    r.A[a, b] = relproject.mm(pairs[a, b], D[a])
                else:
                    assert not cart[a]
                    r.A[a, b] = np.zeros((h, r.H[a]), np.int64)
            D[b] = np.eye(h, dtype=np.int64)
            r.H[b] = h
            continue
        if not size:
            assert h == 0 and stable <= 0, (b, h, stable)
            continue
        Z = np.zeros((h, size), np.int64)
        for a, sl in parents.items():
            r.A[a, b] = np.eye(
                sl.stop - sl.start, size, k=sl.start, dtype=np.int64
            ).T.copy()
            if (a, b) in pairs:
                Z[:, sl] = relproject.mm(pairs[a, b], D[a])
            else:
                assert not cart[a] or h == 0
        B, free, k = relproject.reduce(b, size, Z, stable, 14, control)
        assert r.flint(Z).rank() == h
        witnessed[name(t), y] = size, k, len(free), h
        if stable >= 0:
            assert stable == len(free)
        assert len(free) >= stable
        if not free:
            for a in parents:
                r.links[a, sum(t) - sum(a[0])].remove(b)
                del r.A[a, b]
            continue
        r.H[b] = len(free)
        D[b] = Z[:, free]
        for a, sl in parents.items():
            r.A[a, b] = B[:, sl]

    return witnessed, pairs, D


def test(z, prior, todo, cart, control):
    witnessed, pairs, D = reduce_all(z, prior, todo, cart, control)
    expected = {
        ("HFE", 11): (27, 21, 6, 6),
        ("HFE", 13): (95, 94, 1, 1),
        ("HFF", 13): (38, 37, 1, 0),
        ("GFF", 11): (6, 5, 1, 0),
        ("GGF", 11): (3, 3, 0, 0),
        ("HGE", 11): (16, 13, 3, 3),
        ("HGE", 13): (77, 72, 5, 5),
        ("HGF", 13): (31, 29, 2, 1),
        ("HGG", 13): (5, 4, 1, 0),
        ("GEEB", 13): (1116, 1087, 29, 29),
        ("GFEB", 13): (1841, 1732, 109, 109),
        ("GFFB", 13): (768, 722, 46, 41),
    }
    print("signed stable presentations: diagram length inputs relations upper diagonal")
    for key, row in expected.items():
        assert witnessed[key] == row, (key, witnessed[key])
        print(*key, *row)

    row = pairs[(inv("HGE"), 13), (inv("HGF"), 13)]
    assert row.shape == (1, 5) and row.tolist() == [[128, 12, 0, 0, 169]]
    print("diagonal HGE to HGF", row.tolist()[0])

    def act(src, dst):
        a = (inv(src), 11)
        b = (inv(dst), 13 if dst in ["GEEB", "GFEB", "GFFB"] else 11)
        return r.A[a, b]

    def kernel(M):
        q, n = r.flint(M).nullspace()
        return np.asarray(q.tolist(), np.int64)[:, :n]

    K = kernel(D[inv("EEEB"), 11])
    assert K.shape == (11, 2)
    L = act("EEDB", "EEEB") @ kernel(D[inv("EEDB"), 11]) % P
    assert r.flint(L).rank() == 1 and not (D[inv("EEEB"), 11] @ L % P).any()
    Z = K
    for t, u in zip(("EEEB", "FEEB", "FFEB"), ("GEEB", "GFEB", "GFFB")):
        Q = act(t, u) @ Z % P
        R = act(t, u) @ L % P
        ranks = tuple(r.flint(x).rank() for x in (Z, Q, R))
        assert ranks == ((2, 2, 1) if t == "FFEB" else (2, 0, 0))
        print("presentation", t, u, *ranks)
        if t != "FFEB":
            M = act(t, "FEEB" if t == "EEEB" else "FFEB")
            Z = M @ Z % P
            L = M @ L % P
