"""Six-letter Gram matrices for G2. All contractions use the trace in seven."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path
import json

import numpy as np
from flint import fmpq_mat
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(
    0,
    str(HERE.parent / "su3_independent_prime_20261118/runtime/work/sp3-native.nosync"),
)
from sp_environment import canonical, fw, is_ferm


def add(*terms):
    out = Counter()
    for t in terms:
        out.update(t)
    return {w: k for w, k in out.items() if k}


def scale(x, c):
    return {w: k * c for w, k in x.items() if k * c}


def mult(*terms):
    out = {(): F(1)}
    for y in terms:
        v = Counter()
        for w, c in out.items():
            for u, k in y.items():
                v[w + u] += c * k
        out = canonical(v)
    return out


def epsilon(i, j, k):
    return parity((i, j, k))


def graviton(s, i):
    axis = ((1, 0), (0, 1))[i]
    g = axis + ((),)
    l = canonical({(((0, 0, (s,)), g),): 1})
    u, v = (s + 1) % 3, (s + 2) % 3
    m = canonical(
        {
            (((0, 0, (u,)), axis + ((v,),)),): F(1, 2),
            (((0, 0, (v,)), axis + ((u,),)),): F(-1, 2),
            (((0, 0, tuple(sorted([u, v]))), g),): (-1) ** s,
        }
    )
    assert not canonical(fw.Q_expr(l)) and not canonical(fw.Q_expr(m))
    return l, m


def substitute(expr, axis, s=None, reverse=False):
    out = Counter()
    for multi, c in expr.items():
        sign = 1
        for h, t in enumerate(multi):
            for i, x in enumerate(t):
                v = list(x)
                k = x[axis] + 1
                if s is None:
                    v[axis] += 1
                else:
                    if reverse:
                        k = int(x[axis] > 0 and s not in x[2])
                        v[axis] -= 1
                        v[2] = tuple(sorted(x[2] + (s,)))
                    else:
                        k *= int(s in x[2])
                        v[axis] += 1
                        v[2] = tuple(j for j in x[2] if j != s)
                    k *= sign * (-1) ** sum(j > s for j in x[2])
                    if is_ferm(x):
                        sign = -sign
                if k:
                    w = t[:i] + (tuple(v),) + t[i + 1 :]
                    out[multi[:h] + (w,) + multi[h + 1 :]] += k * c
    return canonical(out)


def positive(expr):
    return add(
        *(
            substitute(substitute(expr, i, s), i, s, True)
            for i, s in product(range(2), range(3))
        )
    )


def parity(letters):
    return (-1) ** sum(a > b for i, a in enumerate(letters) for b in letters[i + 1 :])


def colour():
    # Seven-dimensional cross product. Oriented triples 124, 235, ..., 713.
    phi = np.zeros((7, 7, 7), dtype=np.int64)
    for i in range(7):
        for a in permutations((0, 1, 3)):
            phi[tuple((i + j) % 7 for j in a)] = parity(a)
    E = np.eye(7, dtype=np.int64)
    P = 3 * (np.einsum("ik,jl->ijkl", E, E) - np.einsum("il,jk->ijkl", E, E))
    P -= np.einsum("ijm,klm->ijkl", phi, phi)
    X = P.reshape(49, 49)
    assert (X @ X == 6 * X).all() and X.trace() == 84
    check = np.einsum("pij,jkl->pikl", P.reshape(49, 7, 7), phi)
    assert not (
        check + check.transpose((0, 3, 1, 2)) + check.transpose((0, 2, 3, 1))
    ).any()
    return P


P = colour()
PERMS = list(permutations(range(6)))
orbits = {}


def contract(u, v):
    if (u, v) in orbits:
        return orbits[u, v]
    args = []
    for j in range(6):
        args.extend((P, [j, u[j], j + 6, v[j] + 6]))
    raw = int(np.einsum(*args, [], optimize=("optimal", 500000)))
    out = F(raw, 6**6)
    for s in PERMS:
        x, y = [None] * 6, [None] * 6
        for i in range(6):
            x[s[i]], y[s[i]] = s[u[i]], s[v[i]]
        x, y = tuple(x), tuple(y)
        orbits[x, y] = orbits[y, x] = out
    return out


def polynomials():
    W = {(s, i): graviton(s, i) for s in range(3) for i in (0, 1)}
    S = canonical({(((1, 0, ()), (0, 1, ())),): 1})
    one = mult(
        S,
        add(*(scale(mult(W[s, i][0], W[s, 1 - i][1]), F((-1) ** i, 6)) for s, i in W)),
    )
    two = add(
        *(
            scale(
                mult(W[s, i][0], W[t, j][0], substitute(W[h, 1 - j][0], 1 - i)),
                epsilon(s, t, h) * (-1) ** (i + j),
            )
            for s, t, h in permutations(range(3))
            for i, j in product(range(2), repeat=2)
        )
    )
    pure = mult(S, S, S)
    assert [len(x) for x in (one, two, pure)] == [18, 30, 1]
    assert all(not canonical(fw.Q_expr(x)) for x in (one, two, pure))
    return [one, two], [pure]


@cache
def label(word):
    letters = sum(word, ())
    assert len(letters) == 6
    pos = sorted(range(6), key=letters.__getitem__)
    sign = parity([i for i in pos if is_ferm(letters[i])])
    indices = [pos.index(i) for i in range(6)]
    nxt = [None] * 6
    for tr in word:
        cycle, indices = indices[: len(tr)], indices[len(tr) :]
        for i in range(len(tr)):
            nxt[cycle[i - 1]] = cycle[i]
    return tuple(letters[i] for i in pos), tuple(nxt), sign


def labels(expr):
    out = defaultdict(Counter)
    for w, c in expr.items():
        content, s, sign = label(w)
        out[content][s] += c * sign
    return out


@cache
def arrangements(content):
    perms = []
    for s in PERMS:
        if all(content[i] == content[j] for i, j in enumerate(s)):
            perms.append((s, parity([j for j in s if is_ferm(content[j])])))
    norm = prod(
        F(factorial(a + b + len(th) - 1), factorial(a) * factorial(b))
        for a, b, th in content
    )
    return perms, norm


@cache
def wick(content, u, v):
    perms, norm = arrangements(content)
    out = 0
    for s, c in perms:
        t = [None] * 6
        for j, i in enumerate(s):
            t[i] = s[v[j]]
        out += c * contract(u, tuple(t))
    return out * norm


def pair(a, b):
    return sum(
        x * y * wick(k, u, v)
        for k in a
        if k in b
        for u, x in a[k].items()
        for v, y in b[k].items()
    )


def partitions(n, k, used=0):
    if n == 0:
        if k == used:
            yield ()
        return
    if k - used > n:
        return
    for i in range(min(used + 1, k)):
        for tail in partitions(n - 1, k, max(i + 1, used)):
            yield (i,) + tail


def singlets(dots):
    # Five packets, formed from paired dotted slots and at most one epsilon in flavour.
    n = 2 * dots + (3 if dots == 2 else 0)
    for packet in partitions(n, 5):
        if any(packet[2 * i] == packet[2 * i + 1] for i in range(dots)):
            continue
        choices = []
        for f in permutations(range(n - 2 * dots)):
            for angles in product((0, 1), repeat=dots):
                tr = []
                c = parity(f) * (-1) ** sum(angles)
                for k in range(5):
                    x = [
                        angles[i // 2] ^ (i % 2)
                        for i in range(2 * dots)
                        if packet[i] == k
                    ]
                    theta = [f[i] for i in range(len(f)) if packet[2 * dots + i] == k]
                    a, b = x.count(0), x.count(1)
                    c *= parity(theta) * factorial(a) * factorial(b)
                    tr.append((a, b, tuple(sorted(theta))))
                choices.append((tuple(tr), c))
        for order in permutations(range(5)):
            if order[0] == 0 and order[1] < order[-1]:
                cuts = [5]
            elif (
                order[0] < min(order[1:3])
                and order[1] < order[2]
                and order[3] < order[4]
            ):
                cuts = [3]
            else:
                continue
            for stop in cuts:
                v = Counter()
                for letters, c in choices:
                    w = tuple(letters[i] for i in order)
                    v[(w,) if stop == 5 else (w[:3], w[3:])] += c
                y = canonical(v)
                if y:
                    yield (packet, order, stop), y


def exact(A):
    return fmpq_mat([list(map(str, r)) for r in A])


def as_strings(M):
    return [[str(x) for x in row] for row in M.tolist()]


def gram(dots, targets, rank):
    rows = []
    pivots = []
    G = []
    for info, expr in singlets(dots):
        w = canonical(fw.Q_expr(expr))
        if not w:
            continue
        x = labels(w)
        norm = pair(x, x)
        if not norm:
            continue
        v = [pair(x, y) for y in rows]
        trial = [row + [a] for row, a in zip(G, v)] + [v + [norm]]
        if exact(trial).det():
            assert not canonical(fw.Q_expr(w))
            G = trial
            rows.append(x)
            pivots.append(info)
        if len(rows) == rank:
            break
    assert len(rows) == rank
    T = [labels(t) for t in targets]
    B = exact(G)
    R = exact([[pair(y, x) for x in T] for y in rows])
    D = exact([[pair(y, x) for x in T] for y in T])
    X = B.solve(R)
    H = D - R.transpose() * X
    assert H[0, 0] > 0 and H.det() > 0 and H == H.transpose() and B * X == R
    transforms = [positive(t) for t in targets]
    assert all(not canonical(fw.Q_expr(t)) for t in transforms)
    L = [labels(t) for t in transforms]
    C = exact([[pair(y, x) for x in L] for y in rows])
    V = exact([[pair(y, x) for x in L] for y in T]) - X.transpose() * C
    M = H.solve(V)
    assert V == V.transpose()
    K = exact([[pair(y, x) for x in L] for y in L]) - C.transpose() * B.solve(C)
    assert K == M.transpose() * H * M
    if dots == 3:
        assert not transforms[0] and not M[0, 0]
    else:
        assert M.det() == 12 and M[0, 0] + M[1, 1] == 8
    return dict(
        forward_return=as_strings(M),
        pivots=pivots,
        gram_minors=str(B.det()),
        raw=as_strings(D),
        projection=as_strings(X),
        harmonic=as_strings(H),
        det=str(H.det()),
    )


if __name__ == "__main__":
    first, second = polynomials()
    out = {}
    for n, dots, targets, rank in [("target", 3, second, 3), ("source", 2, first, 17)]:
        out[n] = gram(dots, targets, rank)
        print(
            n, out[n]["raw"], out[n]["harmonic"], out[n]["det"], len(orbits), flush=True
        )
    data = json.dumps(out, indent=2) + "\n"
    if sys.argv[1:] == ["--write"]:
        (HERE / "gram.json").write_text(data)
    else:
        assert not sys.argv[1:] and data == (HERE / "gram.json").read_text()
