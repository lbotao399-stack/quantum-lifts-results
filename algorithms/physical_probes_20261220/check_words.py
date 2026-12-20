"""Independent signed induction check of the one-mark coefficients.

Work on actual shuffles of two Young modules. Descend from a sorted word by
successive content projectors on the whole tensor and count the words with
a final dotted position. No suffix-intertwiner or trace formula for a mark.
"""

from collections import defaultdict
from itertools import combinations, product
from math import factorial, prod
from fractions import Fraction
from pathlib import Path
import json
import numpy as np

p = 1000003


def rat(z):
    f = Fraction(z)
    return f.numerator * pow(f.denominator, -1, p) % p


def vector(s):
    return tuple(ord(a) - 65 for a in s)


def cols(w):
    return tuple(w[:i].count(q) - q for i, q in enumerate(w))


def tab(t):
    if not t:
        yield ()
        return
    for i, row in enumerate(t):
        if i + 1 == len(t) or row > t[i + 1]:
            v = t[:i] + (row - 1,) + t[i + 1 :]
            for w in tab(tuple(x for x in v if x)):
                yield w + (i,)


def size(t):
    return sum(1 for x in tab(t))


def norm(w):
    x = 1
    c = cols(w)
    for i in range(len(w)):
        for j in range(i + 1, len(w)):
            if w[i] > w[j]:
                d = c[j] - c[i]
                x = x * (d - 1) * pow(d + 1, -1, p) % p
    return x


def lengths(w):
    return tuple(w.count(i) for i in range(max(w, default=-1) + 1))


def parents(t):
    for i in range(len(t)):
        if i + 1 == len(t) or t[i] > t[i + 1]:
            yield tuple(v - (i == j) for j, v in enumerate(t) if v - (i == j)), i


def adjacent(w, i):
    return w[:i] + (w[i + 1], w[i]) + w[i + 2 :]


class Model:
    def __init__(self, s, theta):
        self.m = sum(theta)
        self.d = self.m + 2 * s
        delta = (2,) * s
        a, b = list(tab(theta)), list(tab(delta))
        subsets = [
            tuple(int(i in spots) for i in range(self.d))
            for spots in combinations(range(self.d), 2 * s)
        ]
        state = list(product(subsets, a, b))
        self.n = len(state)
        ii = {q: j for j, q in enumerate(state)}
        self.last = np.array([u[-1] for u, x, y in state], dtype=np.int64)
        self.a = []
        for i in range(self.d - 1):
            diag = []
            ix = []
            off = []
            for j, (u, x, y) in enumerate(state):
                if u[i] != u[i + 1]:
                    diag.append(0)
                    ix.append(ii[adjacent(u, i), x, y])
                    off.append(1)
                    continue
                v = y if u[i] else x
                pos = u[:i].count(u[i])
                co = cols(v)
                d = co[pos + 1] - co[pos]
                f = pow(d, -1, p)
                diag.append(f)
                off.append((1 + f) % p if abs(d) > 1 else 0)
                v = adjacent(v, pos)
                ix.append(j if abs(d) == 1 else ii[(u, x, v) if u[i] else (u, v, y)])
            self.a.append(tuple(np.array(v, dtype=np.int64) for v in [diag, off, ix]))
        r = tuple(i for i, x in enumerate(theta) for _ in range(x))
        c = tuple(range(s)) * 2
        norm0 = rat(
            Fraction(
                len(a) * len(b) * prod(factorial(x) for x in theta) * factorial(s) ** 2,
                factorial(self.m) * factorial(2 * s),
            )
        )
        self.g = np.array(
            [norm(x) * norm(y) * pow(norm(c), -1, p) * norm0 % p for u, x, y in state],
            dtype=np.int64,
        )
        self.root = np.zeros(self.n, dtype=np.int64)
        self.root[ii[(0,) * self.m + (1,) * (2 * s), r, c]] = 1

    def swap(self, v, i):
        q, t, j = self.a[i]
        return (v * q + v[j] * t) % p

    def jm(self, v, i):
        if not i:
            return v * 0
        a = self.swap(v, i - 1)
        return (a + self.swap(self.jm(a, i - 1), i - 1)) % p

    def make(self, w):
        x = self.root
        for j in range(self.m, self.d):
            t = lengths(w[:j])
            c = cols(w)[j]
            for i in range(len(t) + 1):
                if i and i < len(t) and t[i - 1] == t[i]:
                    continue
                y = (t[i] if i < len(t) else 0) - i
                if y != c:
                    x = ((self.jm(x, j) - y * x) % p) * pow(c - y, -1, p) % p
        return x * (self.n * norm(w) * pow(size(lengths(w)), -1, p) % p) % p

    def move(self, x, w, t):
        for j, h in enumerate(t):
            k = w.index(h, j)
            for i in reversed(range(j, k)):
                c = cols(w)
                d = c[i + 1] - c[i]
                assert abs(d) > 1
                x = ((d * self.swap(x, i) - x) % p) * pow(d - 1, -1, p) % p
                w = adjacent(w, i)
        assert w == t
        return x


def replay(s, entry):
    model = Model(s, tuple(entry["theta"]))
    weights = {}
    marks = {}
    with open("mark" + str(s)) as f:
        n, m = map(int, f.readline().split())
        for i in range(n):
            t, c = f.readline().split()
            weights[t] = rat(c)
        for i in range(m):
            t, u, r, c = f.readline().split()
            marks[t, u, r] = rat(c)
    checks = 0
    by = defaultdict(dict)
    for name, val in weights.items():
        start = vector(min(entry["extensions"][name]))
        x = model.make(start)
        assert np.any(x)
        for r, j in parents(lengths(start)):
            v = tuple(i for i, k in enumerate(r) for _ in range(k)) + (j,)
            a = model.move(x, start, v)
            assert int(a @ ((model.g * a) % p)) % p == val * norm(v) % p
            by["".join(chr(64 + i) for i in r)][name] = a
    for r, d in by.items():
        for u, x in d.items():
            for v, y in d.items():
                a = (model.g * x) % p
                if u != v:
                    assert int(a @ y) % p == 0
                m = int((a * model.last) @ y) % p
                assert m == marks.get((u, v, r), 0), (
                    u,
                    v,
                    r,
                    m,
                    marks.get((u, v, r), 0),
                )
                checks += 1
    print(
        s,
        model.n,
        len(weights),
        len(marks),
        checks,
        "direct terminal matrix entries checked",
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    data = json.loads(Path("branch.json").read_bytes())
    for s in (0, 4, 2):
        replay(s, data[str(s)])
