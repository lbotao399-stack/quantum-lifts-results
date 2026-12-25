"""Integral rank in (2r,4,1,1) and independent split-plus-symbol minors."""

from charges import code, base as reference
from scalars import flat, subsets, words
import recompute
from pathlib import Path
from tempfile import TemporaryDirectory

from itertools import combinations, combinations_with_replacement
from functools import cache
from collections import Counter
from math import gcd


def base(w):
    return words(w, (2,) * (sum(w) // 2))


@cache
def odd(x):
    return (sum(i.bit_count() for i in x) - len(x)) % 2


def sort(factors, parity):
    a = 0
    for j, x in enumerate(factors):
        if not parity(x):
            continue
        for y in factors[:j]:
            if x == y:
                return 0, ()
            if x < y and parity(y):
                a += 1
    return (-1) ** a, tuple(sorted(factors))


def packet(x):
    return (x.bit_count() + 1) % 2


def shift(z, j, lower=False):
    out = Counter()
    for xs, b in z.items():
        k = 0
        for i, x in enumerate(xs):
            u = 0
            for pos, y in enumerate(x):
                m = 1 << j
                if lower:
                    if not (y & m) or y & (2 * m):
                        continue
                    c = 1
                else:
                    c = (-1) ** (k + u + (y & (m - 1)).bit_count())
                    u += packet(y)
                    if y & m:
                        continue
                s, v = sort(x[:pos] + bytes([y + m]) + x[pos + 1 :], packet)
                if not s:
                    continue
                a, w = sort(xs[:i] + (bytes(v),) + xs[i + 1 :], odd)
                if a:
                    out[w] += a * s * c * b
            k += odd(x)
    return {x: v for x, v in out.items() if v}


def act(z, slots):
    if not slots:
        out = Counter()
        for xs, n in z.items():
            b, v = sort(xs, odd)
            if b:
                out[v] += b * n
        return out
    for j in slots:
        z = shift(z, j)
    return z


def sub(w, slots):
    a = list(w)
    for i in slots:
        a[i] -= 1
    return tuple(a) if min(a) >= 0 else ()


def merged(xs):
    for i, j in combinations(range(len(xs)), 2):
        yield (bytes(sorted(xs[i] + xs[j])),) + tuple(
            x for k, x in enumerate(xs) if k not in (i, j)
        )


def columns(w, op, e):
    """Raw upper words, without reduction to the hook basis."""

    for k in range(e + 1):
        for slots in combinations(range(len(w)), e - k):
            a = sub(w, slots)
            if not a:
                continue
            if k == 0 and op == "t":
                for xs in base(a):
                    yield act({xs: 1}, slots)
                for f in subsets(a, 4):
                    for xs in base(tuple(x - y for x, y in zip(a, f))):
                        yield act({xs + (flat(f),): 1}, slots)
            if op == "q":
                for other in combinations(range(len(w)), k):
                    b = sub(a, other)
                    if not b:
                        continue
                    for f in subsets(b, 2):
                        p = act({(flat(f),): 1}, other)
                        if not p:
                            continue
                        for xs in base(tuple(x - y for x, y in zip(b, f))):
                            v = Counter()
                            for x, n in p.items():
                                v[xs + x] += n
                                for u in merged(xs):
                                    v[u + x] -= n
                            yield act(v, slots)
            if k == 1 and op == "v":
                for other in combinations_with_replacement(range(len(w)), 3):
                    b = sub(a, other)
                    if not b:
                        continue
                    for xs in base(b):
                        col = Counter()
                        for pos, j in enumerate(other):
                            h = bytes(1 << i for i in other[:pos] + other[pos + 1 :])
                            for i, x in enumerate(xs):
                                for v, n in shift(
                                    {(bytes(sorted(x + h)),): 1}, j
                                ).items():
                                    col[xs[:i] + v + xs[i + 1 :]] += n
                        yield act(col, slots)


class Rows:
    def __init__(self):
        self.idx = {}
        self.tab = {}

    def add(self, col):
        z = {self.idx.setdefault(x, len(self.idx)): n for x, n in col.items() if n}
        while z:
            j = min(z)
            if j not in self.tab:
                d = gcd(*z.values())
                self.tab[j] = {k: v // d for k, v in z.items()}
                return
            a = self.tab[j]
            v, w = z[j], a[j]
            if w != 1:
                g = gcd(v, w)
                v //= g
                w //= g
                if w != 1:
                    z = {k: n * w for k, n in z.items()}
            for k, n in a.items():
                if u := z.get(k, 0) - v * n:
                    z[k] = u
                else:
                    z.pop(k, None)


def projection(t, e):
    z = Rows()
    for i in range(len(t) - 1):
        u = list(t)
        u[i] += 1
        u[i + 1] -= 1
        for op in "qtv":
            for col in columns(tuple(u), op, e):
                z.add(shift(col, i, True))
    prev = len(z.tab)
    ranks = [prev]
    for op in "qtv":
        for col in columns(t, op, e):
            z.add(col)
        ranks.append(len(z.tab) - prev)
    return ranks


def run(r):
    ranks = projection((2 * r, 4, 1, 1), 2)
    print(
        r, "lowerings, products, with translations, with variation", *ranks, flush=True
    )
    assert ranks == [304, 10, 13, 14]


def symbols():
    tab = reference("B")[(10, 4, 1, 1)]
    assert tab["stable"][14] - tab["stable_image"][14] == 15
    with TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        recompute.compile_profiles(root)
        for g, r in [("C", 5), ("B", 6), ("C", 6)]:
            t = (2 * r, 4, 1, 1)
            for p in (251, 239):
                seen = recompute.verify_group(root, g, r, 0, [t], p)
                key = (g, r, 0, code(t), 2 * r + 4)
                h, a, m, digest = seen[key]
                assert m == 15
                print(g, r, p, code(t), h, a, m, digest, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for r in range(5, 10):
        run(r)
    symbols()
