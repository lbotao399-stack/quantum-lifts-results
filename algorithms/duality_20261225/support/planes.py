"""Three-plane centralizer constraints on the first complementary representation."""

from collections import defaultdict
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

from character import allowed, local, profile as counts
import four_rows as f
import jets

reverse = sys.argv[1:] == ["--reverse"]
P = 239 if reverse else 251
k = 4  # ordinary labels before the graded specialization


def add(out, x, c=1):
    for i, v in x.items():
        a = (out.get(i, 0) + c * v) % P
        if a:
            out[i] = a
        else:
            out.pop(i, None)


def insert(row, basis):
    # Triangular reduction in the raw monomial basis.
    for i in sorted(basis, reverse=reverse):
        if i in row:
            add(row, basis[i], -row.pop(i))
    if row:
        i = (max if reverse else min)(row)
        z = pow(row.pop(i), -1, P)
        basis[i] = {v: z * c % P for v, c in row.items()}


@cache
def weight(w):
    return tuple(sum((a >> i) & 1 for a in w) for i in range(k))


@cache
def allwords(b, y):
    e = sum(b) - y
    if min(b) < 0 or e < 0 or e > 2 or y < 2:
        return ()
    if e == 0:
        return (f.flat(b),)
    z = []
    for j in combinations(range(k), e + 1):
        a = f.sub(b, j)
        if a:
            z.append(bytes(sorted(f.flat(a) + bytes([sum(1 << i for i in j)]))))
    if e == 2:
        for j, pair in combinations(combinations(range(k), 2), 2):
            a = f.sub(b, j + pair)
            if a:
                z.append(
                    bytes(
                        sorted(
                            f.flat(a) + bytes(sum(1 << i for i in g) for g in (j, pair))
                        )
                    )
                )
    assert len(z) == len(set(z)) == local(b, e, False)
    return tuple(sorted(z))


@cache
def hook(b, y):
    e = sum(b) - y
    p = {}
    for j in sorted(combinations(range(k), e), reverse=reverse):
        z = f.sub(b, j)
        if not z:
            continue
        a = f.act({(f.flat(z),): 1}, j)
        insert({v[0]: c % P for v, c in a.items() if c % P}, p)

    assert len(p) == comb(sum(x != 0 for x in b) - 1, e), (b, y, e, p)
    return p


@cache
def good(w):
    return w in hook(weight(w), len(w))


@cache
def expand(w):
    return {w: 1, **hook(weight(w), len(w)).get(w, {})}


def coords(z, b, y):
    h = hook(b, y)
    # triangular hook basis. take each pivot once.
    out = {}
    for i in sorted(h, reverse=reverse):
        if i in z:
            c = z.pop(i)
            add(z, h[i], -c)
            out[i] = c
    out.update(z)
    return out


@cache
def move(w, i):
    # simple raising.
    v = {}
    for a, m in expand(w).items():
        for j, p in enumerate(a):
            if not (p & (2 << i)) or (p & (1 << i)):
                continue
            s, z = f.sort(a[:j] + bytes([p - (1 << i)]) + a[j + 1 :], f.packet)
            if s:
                add(v, {bytes(z): s * m})
    if not v:
        return ()
    out = coords(v, weight(next(iter(v))), len(w))
    if good(w):
        assert all(good(x) for x in out)
    return tuple(out.items())


def raise_col(xs, i):
    out = {}
    for j, w in enumerate(xs):
        for a, m in move(w, i):
            if good(a) and all(good(y) for h, y in enumerate(xs) if h != j):
                continue
            s, z = f.sort(xs[:j] + (a,) + xs[j + 1 :], f.odd)
            if s:
                add(out, {z: s * m})
    return out


@cache
def choose(w, y, e):
    if e < 0:
        return ()
    a = []
    for b in f.subsets(w, y + e):
        for x in allwords(b, y):
            if y > 2 or good(x):
                a.append((x, tuple(u - v for u, v in zip(w, b))))
    return tuple(a)


@cache
def words(w, profile):
    if not profile:
        return ((),) if not any(w) else ()
    e = sum(w) - sum(profile)
    if e < 0:
        return ()
    y = profile[0]
    out = []
    for u in range(e + 1):
        for x, left in choose(w, y, u):
            for xs in words(left, profile[1:]):
                if xs and len(xs[0]) == y and (x > xs[0] or x == xs[0] and f.odd(x)):
                    continue
                out.append((x,) + xs)
    return tuple(out)


def raw(r):
    b = (2 * r - 2, 3, 3, 2)
    for profile in [(6,) + (2,) * (r - 1), (4, 4) + (2,) * (r - 2)]:
        for xs in words(b, profile):
            if all(map(good, xs)):
                continue
            s, z = f.sort(xs, f.odd)
            assert s
            yield z


@cache
def mul(x, y):
    z = {}
    for a, u in expand(x).items():
        for b, v in expand(y).items():
            s, w = f.sort(a + b, f.packet)
            if s:
                add(z, {bytes(w): u * v * s})
    return coords(z, weight(x + y), len(x) + len(y))


def mark(xs, parents):
    if not xs:
        yield (), 1
        return
    # set partitions of labelled hooks into parents subsets
    if len(xs) < parents or parents == 0:
        return
    x = xs[0]
    for tail, c in mark(xs[1:], parents - 1):
        yield (x,) + tail, c
    for tail, c in mark(xs[1:], parents):
        b = 0
        for j, y in enumerate(tail):
            for a, m in mul(x, y).items():
                yield tail[:j] + (a,) + tail[j + 1 :], c * m * (-1) ** (b * f.odd(x))
            b += f.odd(y)


def top(xs, r):
    out = {}
    for a, c in mark(xs, r):
        if all(map(good, a)):
            continue
        s, z = f.sort(a, f.odd)
        if s:
            add(out, {z: c * s})
    return out


def profiles(r, y):
    if r <= 0 or y < 2 * r:
        return []
    return [
        u + (2,) * (r - len(u))
        for u in {0: [()], 2: [(4,)], 4: [(6,), (4, 4)]}[y - 2 * r]
        if r >= len(u)
    ]


def alltop(w, y, r, marked=False):
    for profile in profiles(r, y):
        for xs in words(w, profile):
            if not marked or all(map(good, xs)):
                yield xs


def pivots(rows):
    # sparse elimination. Eliminate basis in reverse without filling until absolutely needed
    tab = {}
    order = {}
    for row in rows:
        v = {}
        for h, u in row.items():
            v[order.setdefault(h, len(order))] = u
        while v:
            i = min(v)
            x = v.pop(i)
            if i not in tab:
                m = pow(x, -1, P)
                tab[i] = {j: b * m % P for j, b in v.items()}
                break
            add(v, tab[i], -x)
    names = list(order)
    out = {}
    for i in sorted(tab, reverse=True):
        v = tab[i]
        for j in list(v):
            if j in tab:
                add(v, tab[j], -v.pop(j))
        out[names[i]] = {names[j]: n for j, n in v.items()}
    return out


@cache
def block(b, y, r):
    assert r == 3
    seq = [xs for n in range(r + 1, y // 2 + 1) for xs in alltop(b, y, n, True)]
    if reverse:
        seq.reverse()
    basis = pivots(top(xs, r) for xs in seq)
    assert len(basis) == allowed(b, y), (b, y, len(basis), allowed(b, y))
    return basis


@cache
def check(xs):
    if all(map(good, xs)):
        return {}
    z = b"".join(xs)
    basis = block(weight(z), len(z), len(xs))
    return {key: (-v) % P for key, v in basis[xs].items()} if xs in basis else {xs: 1}


def proj(xs, r):
    out = {}
    for ids in combinations(range(len(xs)), r):
        sub = tuple(xs[i] for i in ids)
        v = check(sub)
        if not v:
            continue
        tail = tuple(x for h, x in enumerate(xs) if h not in ids)
        s = (-1) ** sum(
            f.odd(xs[i]) * f.odd(xs[j]) for i in ids for j in range(i) if j not in ids
        )
        for key, c in v.items():
            add(out, {(key, tail): s * c})
    return out


def test(r, exe):
    # The joint kernel of the simple raisings and all three-plane tests
    # represents the highest multiplicity in the quotient by r separate hooks.
    tab = defaultdict(dict)
    cols = list(raw(r))
    if reverse:
        cols.reverse()
    assert len(set(cols)) == len(cols)
    for j, xs in enumerate(cols):
        for i in range(k - 1):
            for key, v in raise_col(xs, i).items():
                tab[i, key][j] = v
        for key, v in proj(xs, 3).items():
            tab[k, key][j] = v
    digest = sha256()
    for row in tab.values():
        digest.update(repr(sorted(row.items())).encode("ascii") + b"\n")
    rk = jets.rank(exe, list(tab.values()), len(cols))
    bound = len(cols) - rk
    raw_count, low, high, marked, excess = counts(r)
    print(
        r,
        len(cols),
        len(tab),
        sum(map(len, tab.values())),
        rk,
        bound,
        low + bound,
        marked,
        digest.hexdigest(),
        flush=True,
    )
    assert bound == excess and low + bound == marked
    assert high >= excess and marked <= raw_count


def main():
    jets.o.P = P
    with TemporaryDirectory() as tmp:
        d = Path(tmp).resolve()
        c = jets.recompute.colour
        c.HERE = jets.HERE
        c.compile_in(d, ["sparse"])
        print(
            "field",
            P,
            "rank columns rows entries matrix_rank remainder total_bound marked sha256",
            flush=True,
        )
        for r in range(4, 10):
            test(r, d / "sparse")
        print("different subblocks", block.cache_info().currsize)
        assert block.cache_info().currsize == allowed.cache_info().currsize


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--reverse"]):
        raise RuntimeError("enable assertions, optionally --reverse")
    main()
