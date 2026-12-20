"""Finite polynomial prescription for a fixed deficit. Uses exact rational arithmetic.

This is the direct, uncompressed-in-flavour version of RULE.md. The number
of cores grows rapidly with c. Use the proved small minors for large tests.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import argparse
import hashlib

# Traces use insertion bits 1 for L and 2 for M. A term consists of a
# power of N and a sorted tuple of symmetric traces (bits, scalar word).
ONE = {(0, ()): 1}
ODD = (1, 2)
IDENTITY = (1, 0, 0, 1)
AUX = (IDENTITY, (1, 0, 0, -1), (0, 1, 0, 0), (0, 0, 1, 0))
CLOSED = 4


def add(a, b, f=1):
    if f:
        for k, v in b.items():
            u = a.get(k, 0) + v * f
            if u:
                a[k] = u
            else:
                a.pop(k, None)
    return a


def multiply(a, b):
    out = {}
    for (n, A), x in a.items():
        for (m, B), y in b.items():
            signs = [(p, q) for p in A if p[0] in ODD for q in B if q[0] in ODD]
            if any(p == q for p, q in signs):
                continue
            k = n + m, tuple(sorted(A + B))
            out[k] = out.get(k, 0) + x * y * (-1) ** sum(p > q for p, q in signs)
    return {k: v for k, v in out.items() if v}


def words(t):
    if not t:
        yield ()
        return
    for i in sorted(set(t)):
        j = t.index(i)
        for w in words(t[:j] + t[j + 1 :]):
            yield (i,) + w


def mean(w, g):
    if (len(w) + g.bit_count()) % 2:
        return {}
    if not w:
        return ONE if g == 3 else {(1, ()): 1}
    return {(0, ((g, tuple(sorted(w))),)): 1}


def cut(g, u, v):
    out = multiply(trace(u, 3), trace(v, g))
    if g == 3:
        return out
    add(out, multiply(trace(u, g), trace(v, 3)))
    if not g:
        add(out, multiply(trace(u, 1), trace(v, 2)), -1)
        add(out, multiply(trace(u, 2), trace(v, 1)))
        add(out, trace(u[::-1] + v, 3), -4 * (-1) ** len(u))
    return out


@lru_cache(32000)
def difference(w, g):
    # Difference from the increasing word, by adjacent interchanges.
    out = {}
    for i, (a, b) in enumerate(zip(w, w[1:])):
        if a <= b:
            continue
        t = w[i + 2 :] + w[:i]
        for j, k in enumerate(t):
            if k == 3 - a - b:
                sign = 1 if (b - a) % 3 == 1 else -1
                add(out, cut(g, t[:j], t[j + 1 :]), -2 * sign)
        add(out, difference(w[:i] + (b, a) + w[i + 2 :], g))
        break
    return out


@lru_cache(32000)
def increasing(t, g):
    out = mean(t, g).copy()
    if len(set(t)) < 3:
        return out
    pieces = {}
    count = 0
    for w in words(t):
        add(pieces, difference(w, g))
        count += 1
    return add(out, pieces, -F(1, count))


@lru_cache(32000)
def trace(w, g):
    return add(increasing(tuple(sorted(w)), g).copy(), difference(w, g))


def mat(A, B):
    a, b, c, d = A
    i, j, k, ell = B
    return (a * i + b * k, a * j + b * ell, c * i + d * k, c * j + d * ell)


@lru_cache(10000)
def orders(t):
    return tuple(words(t))


@lru_cache(24000)
def concatenations(paths):
    # Sum all orders of a given collection of paths. Move gauginos
    # through even scalars to the right. Preserve the odd marker signs.
    if not paths:
        return {(IDENTITY, (), 0): 1}
    out = Counter()
    preceding = 0
    for i, (g, t, u) in enumerate(paths):
        rest = paths[:i] + paths[i + 1 :]
        v = orders(t)
        for (B, w, h), a in concatenations(rest).items():
            if g & h:
                continue
            m = mat(AUX[u], B)
            if not any(m):
                continue
            f = (-1) ** ((g in ODD) * preceding + int(bool(g & 2 and h & 1)))
            for z in v:
                out[m, z + w, g | h] += F(a * f, len(v))
        preceding += int(g in ODD)
    return {k: v for k, v in out.items() if v}


@lru_cache(24000)
def cycle(paths, resolvent):
    # For a log cycle sum all orders and divide by its length. For
    # a nonconstant mixed factor take a K trace of the inverse series.
    n = len(paths)
    scalar = (-1) ** (n + int(not resolvent))
    den = 2 if resolvent else 2 * n
    out = {}
    for (A, w, g), a in concatenations(paths).items():
        if resolvent:
            assert not g
            g = 3
        tr = A[0] + A[3]
        if tr:
            add(out, trace(w, g), a * F(tr * scalar, den))
    return out


def partitions(paths, mixed):
    # Choose a nonempty scalar-only sublist for g-S, or a cycle
    # containing the first label for P_0. Repetitions stay polarized.
    def step(i, first, last, mask, passed, sign):
        if i == len(paths):
            if first:
                yield first, last, sign
            return
        p = paths[i]
        g = p[0]
        if not (mask & g) and not (mixed and g):
            f = sign * (-1) ** (passed * (g in ODD))
            yield from step(i + 1, first + (p,), last, mask | g, passed, f)
        if mixed or i:
            yield from step(
                i + 1, first, last + (p,), mask, passed + int(g in ODD), sign
            )

    yield from step(0, (), (), 0, 0, 1)


@lru_cache(24000)
def raw(paths, ell):
    # Coefficient of P_0 (g-S)^ell, before moving markers to the far left.
    if not paths:
        return {} if ell else ONE
    if ell > sum(not g for g, t, u in paths):
        return {}
    out = {}
    for first, rest, sign in partitions(paths, bool(ell)):
        term = cycle(first, bool(ell))
        if term:
            add(out, multiply(term, raw(rest, max(0, ell - 1))), sign)
    return out


def opens(paths, ell):
    k = sum(g in ODD for g, t, u in paths)
    return add({}, raw(paths, ell), (-1) ** (k * (k - 1) // 2))


def cores(c, r):
    # Pencils use IDENTITY,H,E,F for 0,1,2,3 respectively. 4 is a closed trace.
    options = []
    for v in product(range(r + 1), repeat=3):
        t = tuple(i for i, a in enumerate(v) for _ in range(a))
        for g in range(4):
            n = len(t) + g.bit_count()
            if not n:
                continue
            choices = [1, 2, 3] if n % 2 else [0, CLOSED]
            for u in choices:
                if u == 0 and not t:
                    continue
                options.append(((g, t, u), v + (g & 1, g >> 1)))
    options.sort(key=lambda it: (len(it[0][1]), it[0]))
    assert [g for (g, t, u), v in options if not t and u != CLOSED] == [1] * 3 + [2] * 3
    for j in range(2 * r - c + 4):
        target = c + r + 3 + j
        if 3 * r + 2 * min(j, 3) < target:
            continue

        def extend(start, need, paths, closed, balance):
            left = (
                sum(need[:3])
                + min(need[3], max(0, 3 - start))
                + min(need[4], min(3, max(0, 6 - start)))
            )
            if len(paths) + left < target or abs(balance) > left:
                return
            if not any(need):
                yield j, tuple(paths), tuple(closed)
                return
            for pos in range(start, len(options)):
                item, counts = options[pos]
                g, t, u = item
                if len(t) > left:
                    break
                if any(a > b for a, b in zip(counts, need)):
                    continue
                rem = tuple(b - a for a, b in zip(counts, need))
                nxt = pos + int(g in ODD)
                if u == CLOSED:
                    yield from extend(nxt, rem, paths, closed + [item], balance)
                else:
                    yield from extend(
                        nxt, rem, paths + [item], closed, balance + (u == 2) - (u == 3)
                    )

        yield from extend(0, (r, r, r, j, j), [], [], 0)


def by_linear(a, b):
    # Multiply coefficient list by d+b.
    return [x * b + y for x, y in zip(a + [0], [0] + a)]


def row(c, r, core):
    j, paths, closed = core
    spec = ONE
    for g, t, u in closed:
        spec = multiply(spec, mean(t, g))
    out = {}
    fall = [F(1, 2**j)]
    for k in range(j):
        fall = by_linear(fall, c + 2 - r - k)
    for ell in range(1 + sum(not g for g, t, u in paths)):
        for (n, traces), v in multiply(opens(paths, ell), spec).items():
            a = fall
            for _ in range(n):
                a = by_linear(a, 2 * c + 4)
            add(out, {(traces, i): x for i, x in enumerate(a)}, v)
        fall = [F(x, ell + 1) for x in by_linear(fall, c + 2 - r - j - ell)]
    return out


def specialize(poly, d):
    out = {}
    for (col, k), v in poly.items():
        add(out, {col: v}, d**k)
    return out


def insert(basis, a):
    a = a.copy()
    while a:
        j = min(a)
        if j not in basis:
            basis[j] = {k: F(v, a[j]) for k, v in a.items()}
            return True
        add(a, basis[j], -a[j])
    return False


def solve(c, ds):
    # Equality of degrees in (1) is tested by exact rank. A rational
    # dependence between polynomial rows persists under every specialization.
    basis = {}
    a = (c + 1) // 2
    for r in range(a, 2 * a):
        h = hashlib.sha256()
        number = 0
        for core in cores(c, r):
            v = row(c, r, core)
            number += 1
            h.update(repr((core, sorted(v.items()))).encode() + b"\n")
            insert(basis, v)
        print(
            "grade",
            r,
            "cores",
            number,
            "polynomial span",
            len(basis),
            h.hexdigest(),
            flush=True,
        )
        later = []
        for d in ds:
            full = {}
            positive = {}
            for poly in basis.values():
                v = specialize(poly, d)
                insert(full, v)
                v.pop((), None)
                insert(positive, v)
            hit = len(full) > len(positive)
            print(
                "d",
                d,
                "full",
                len(full),
                "positive",
                len(positive),
                "first hit" if hit else "unhit",
                flush=True,
            )
            if not hit:
                later.append(d)
        ds = later
        if not ds:
            return
        if r == 2 * a - 2:
            print("first hit by the proved reciprocal upper bound", 2 * a - 1, "at", ds)
            return
    raise AssertionError("failed to reproduce the upper bound")


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("c", type=int)
    parser.add_argument("d", type=int, nargs="+")
    args = parser.parse_args()
    if args.c < 1 or min(args.d) < 1 or 2 * args.c + min(args.d) < 5:
        parser.error("use positive c,d and N>=9")
    solve(args.c, args.d)


if __name__ == "__main__":
    main()
