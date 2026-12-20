"""All cochain characters and the first page with every positive hook retained."""

from functools import cache
from collections import Counter
from math import factorial, prod
from itertools import product
from pathlib import Path
import sys, resource
from collections import defaultdict
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "su_windows_20261220"))
import characters as c

N = 11


@cache
def lift(cyc):
    if not cyc:
        return {(): 1}
    a = Counter()
    r = cyc[-1]
    for z, v in lift(cyc[:-1]).items():
        a[tuple(sorted(z + (r, r), reverse=True))] += v
        a[tuple(sorted(z + (2 * r,), reverse=True))] += v
    return dict(a)


@cache
def rel(cyc):
    y = sum(cyc)
    n = 0
    for q in range(N + 1, y + 1):
        for t in c.partitions(y - q, q):
            w = tuple(b for i in (q,) + t for b in (i, i))
            m = sum(a * c.character(w, z) for z, a in lift(cyc).items())
            assert not m % 2 ** len(cyc)
            n += m // 2 ** len(cyc)
    return n


def ad(n, cyc):
    return rel(cyc), 0


c.ad = ad
c.LIMIT[11] = 36


def trim(q):
    return tuple(k for k in q if k)


def collect():
    table = {}
    e = Counter()
    v = Counter()
    for t in c.diagrams(11):
        if sum(t) < 12:
            continue
        r = [a for a, b in c.cochains(11, t)]
        if sum(r) == 0:
            continue
        n = sum((-1) ** i * x for i, x in enumerate(r))
        table[t] = r
        e[2 * sum(t) + sum(t[3:])] += n
        v[n] += 1
    import json

    Path("relations.json").write_text(
        json.dumps([dict(t=t, D=r) for t, r in table.items()])
    )
    print(
        "indices",
        e,
        "negative",
        [(n, a) for n, a in v.items() if n < 0][:20],
        "zero",
        v[0],
        "pos",
        sum(a for n, a in v.items() if n > 0),
        "total",
        sum(e.values()),
    )
    assert len(table) == 513 and sum(map(sum, table.values())) == 2738947


@cache
def remove(w, r):
    v = [x - i for i, x in enumerate(w)]
    out = []
    for i, h in enumerate(v):
        b = h - r
        if b < 1 - len(w) or b in v:
            continue
        u = v.copy()
        u[i] = b
        u.sort(reverse=True)
        out.append((trim([m + j for j, m in enumerate(u)]), (-1) ** (u.index(b) - i)))
    return tuple(out)


from fractions import Fraction
import json


@cache
def link(w, a):
    if not a:
        return int(not w)
    u = abs(a[0])
    m = 0
    for v, x in remove(w, u):
        for z, y in remove(v, u):
            m += x * y * link(z, a[1:])
    for v, x in remove(w, 2 * u):
        m += (1 if a[0] > 0 else -1) * x * link(v, a[1:])
    assert not m % 2
    return m // 2


@cache
def starts(p):
    return tuple(
        (12 + p - v, 12 + v) + (2,) * v + (1,) * (p - 2 * v) for v in range(p // 2 + 1)
    )


@cache
def paths(d, p):
    # all excess open words
    if d < 12 + p:
        return {}
    A = Counter()
    for splits in c.partitions(d - 12 - p):
        fields = [(k + 1, m) for k, m in Counter(splits).items()]
        for cycles in product(*(c.partitions(m) for _, m in fields)):
            N = 12 + p - len(splits)
            adj = tuple(
                (-1) ** (k - 1) * r for (k, m), z in zip(fields, cycles) for r in z
            )
            z0 = prod(c.cen(x) for x in cycles)
            extra = Counter({(): Fraction(1)})
            for (k, m), cycle in zip(fields, cycles):
                for r in cycle:
                    B = Counter()
                    for w, e in extra.items():
                        for s in c.partitions(k):
                            B[
                                tuple(sorted(w + tuple(r * x for x in s), reverse=True))
                            ] += e / c.cen(s)
                    extra = B
            for singles in c.partitions(N):
                val = sum(link(w, adj + singles) for w in starts(p))
                if not val:
                    continue
                for e, v in extra.items():
                    A[tuple(sorted(e + singles, reverse=True))] += (
                        v * val / (c.cen(singles) * z0)
                    )
    return {u: v for u, v in A.items() if v}


@cache
def stable(n, q, low=0):
    if not n:
        return {(): Fraction(1)} if not q else {}
    if n % 2 or q < 0:
        return {}
    out = Counter()
    for k in range(2, n + 1, 2):
        for e in range(low, q + 1):
            hook = (k,) + (1,) * e
            for r in range(1, n // k + 1):
                for a, f in stable(n - k * r, q - e * r, low).items():
                    for z in c.partitions(k + e):
                        w = tuple(sorted(a + tuple(r * b for b in z), reverse=True))
                        out[w] += (
                            f
                            * k
                            * (-1) ** ((r - 1) * e)
                            * c.character(hook, z)
                            / (n * c.cen(z))
                        )
    return {k: f for k, f in out.items() if f}


def count(d, p, q):
    delta = d - 12 - p - q
    A = Counter()
    for n in range(0, delta + 1, 2):
        for a, f in stable(n, q).items():
            for b, g in paths(d - n - q, p).items():
                A[tuple(sorted(a + b, reverse=True))] += f * g
    return {z: v for z, v in A.items() if v}


def first_page():
    data = {tuple(v["t"]): v["D"] for v in json.load(open("relations.json"))}
    table = defaultdict(dict)
    for d in range(12, 19):
        for p in range(d - 11):
            for q in range(d - 11 - p):
                a = count(d, p, q)
                if not a:
                    continue
                vol = []
                for t in c.partitions(d):
                    if 2 * d + sum(t[3:]) > 36 or (len(t) > 3 and t[3] > 2):
                        continue
                    n = sum(v * c.character(t, z) for z, v in a.items())
                    assert n >= 0 and n.denominator == 1, (t, p, q, n)
                    if n:
                        table[t][p, q] = int(n)
                        vol.append((int(n), t))
                if vol:
                    print(
                        d,
                        p,
                        q,
                        len(vol),
                        sum(n for n, t in vol),
                        max(vol),
                        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                        flush=True,
                    )
        link.cache_clear()
        remove.cache_clear()
    assert sum(sum(r.values()) for r in table.values()) == 1157193
    print("count", len(table), sum(sum(r.values()) for r in table.values()))
    for t in set(data) | set(table):
        n = sum((-1) ** i * x for i, x in enumerate(data.get(t, ())))
        m = sum((-1) ** (sum(t) - p - q) * x for (p, q), x in table[t].items())
        assert n == m, (t, n, m)
    Path("e1.json").write_text(
        json.dumps(
            [
                {"t": t, "dims": [[p, q, x] for (p, q), x in r.items()]}
                for t, r in table.items()
            ]
        )
    )


@cache
def fixed(z):
    ans = 1
    for i, m in Counter(z).items():
        n = 0
        for j in range(m // 2 + 1):
            if i % 2 and 2 * j != m:
                continue
            n += factorial(m) // (factorial(m - 2 * j) * factorial(j) * 2**j) * i**j
        ans *= n
    return ans


@cache
def cover(y):
    m = sum(v * (-1) ** len(z) * fixed(z) for z, v in lift(y).items())
    assert m % 2 ** len(y) == 0
    return m // 2 ** len(y)


rho = (9, 7, 5, 3, 1)
rootB = tuple(t for t in product((0, -1, 1), repeat=5) if 1 <= sum(map(abs, t)) <= 2)
assert len(rootB) == 50


@cache
def adams(w, k):
    out = Counter({w: 5})
    for v in rootB:
        a = tuple(x + 2 * k * y for x, y in zip(w, v))
        b = tuple(abs(x) for x in a)
        if len(set(b)) < 5:
            continue
        z = sum(x < 0 for x in a) + sum(
            i < j and x < y for i, x in enumerate(b) for j, y in enumerate(b)
        )
        out[tuple(sorted(b, reverse=True))] += (-1) ** z
    return tuple((k, v) for k, v in out.items() if v)


@cache
def weyl(z, b=rho):
    if not z:
        return int(b == rho)
    if b[0] - 9 > 2 * sum(z) or sum(b) - 25 > 4 * sum(z):
        return 0
    return sum(u * weyl(z[:-1], v) for v, u in adams(b, z[-1]))


def chains(n, z):
    return cover(z), weyl(z)


def upper(d):
    A = {}
    for y in range(0, d + 1, 2):
        if not y and d:
            continue
        row = stable(y, d - y)
        if not row:
            continue
        D = factorial(d)
        A[y] = {z: int(v * D) for z, v in row.items()}
        assert all(v * D == A[y][z] for z, v in row.items())
    return A


def main():
    for d in range(19):
        for a in c.partitions(d):
            assert cover(a) - weyl(a) == rel(a), (a, cover(a), weyl(a), rel(a))
        print(
            "colour",
            d,
            cover((1,) * d),
            weyl((1,) * d),
            rel((1,) * d),
            round(time.process_time(), 3),
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            flush=True,
        )
        c.character.cache_clear()
    c.ad = chains
    c.cycle_weights.cache_clear()
    table = []
    D = {tuple(x["t"]): x["D"] for x in json.load(open("relations.json"))}
    for d in range(19):
        A = upper(d)
        for t in c.diagrams(11):
            if sum(t) != d:
                continue
            U, C = map(list, zip(*c.cochains(11, t)))
            I = [x - y for x, y in zip(U, C)]
            assert I == D.get(t, [0] * (d + 1)), (t, I, D.get(t))
            H = [0] * (d + 1)
            for y, a in A.items():
                h = sum(c.character(t, z) * v for z, v in a.items())
                assert h >= 0 and h % factorial(d) == 0
                H[y] = h // factorial(d)
            assert (
                sum((-1) ** j * (x - h) for j, (x, h) in enumerate(zip(U, H))) == 0
            ), t
            table.append(dict(t=t, cover=U, finite=C, relations=I, stable=H))
        print(
            "Taylor",
            d,
            len(table),
            round(time.process_time(), 3),
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            flush=True,
        )
    Path("spectrum.json").write_text(json.dumps(table))


if __name__ == "__main__":
    collect()
    first_page()
    main()
