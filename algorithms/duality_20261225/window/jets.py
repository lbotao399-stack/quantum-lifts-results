"""Restrictions to r planes, with independent polarized lower bounds."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement as cwr
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import io
import subprocess
import sys
from charges import HERE
import occupied as o
import recompute


# Common scalar relations, then multiplication and translation, then the
# quartic current. Only the terms with more than r factors are needed.
def remain(t, slots):
    w = list(t)
    for i in slots:
        w[i] -= 1
    return tuple(w) if min(w) >= 0 else None


@cache
def tr(x, i):
    z = Counter()
    for v, n in o.basis[x].items():
        for w, b in o.t.tx(v, i):
            z[w] += n * b
    out = {}
    if z:
        b = o.hook(o.wt(next(iter(z))), len(x))
        assert not o.eliminate({x: n % o.P for x, n in z.items() if n % o.P}, b, out)
    return tuple(out.items())


def T(z, slots):
    for i in slots:
        out = Counter()
        for xs, b in z.items():
            k = 0
            for j, x in enumerate(xs):
                for y, n in tr(x, i):
                    a, v = o.sort(xs[:j] + (y,) + xs[j + 1 :])
                    if a:
                        out[v] += a * n * b * (-1) ** k
                if i >= 2:
                    k += o.odd(x)
        z = {k: v % o.P for k, v in out.items() if v % o.P}
    return z


@cache
def scalar(w, length, r):
    return [tuple(sorted(xs)) for xs in o.inputs(w, length, 0, r)]


@cache
def termr(xs, r):
    # The terms at exactly r factors that cancel the r-plane coefficient
    # of an assigned high monomial. The omitted terms have <r factors.

    out = Counter({xs: 1})
    for blocks, rest in o.parts(len(xs), len(xs) - r):
        perm = tuple(i for b in blocks for i in b) + rest
        odd = [i for i in perm if o.odd(xs[i])]
        sign = o.t.sg(sum(x > y for i, x in enumerate(odd) for y in odd[i + 1 :]))
        groups = tuple(b"".join(xs[i] for i in u) for u in blocks)
        a, z = o.t.sortpoly(groups + tuple(xs[i] for i in rest))
        if a:
            for t in z:
                if t not in o.basis:
                    o.hook(o.wt(t), len(t))
            out[z] -= sign * a
    return {k: v for k, v in out.items() if v}


def product_rel(xs, x, r):
    out = Counter()
    for v, n in termr(xs, r).items():
        s, z = o.sort(v + (x,))
        if s:
            out[z] += s * n
    return out


@cache
def Vsingle(x, abc):
    # Polarize the direction in the cubic variation. Move the two external
    # parameters attached to the dots through the selected translation.

    out = Counter()
    for k, i in enumerate(abc):
        z = abc[:k] + abc[k + 1 :]
        c, f = o.t.unit(bytes(o.t.idc[t] for t in z) + x)
        if not c:
            continue
        if i < 2:
            c *= (-1) ** (1 + sum(j < 2 for j in abc[:k]))
        o.hook(o.wt(f), len(f))
        for y, n in tr(f, i):
            out[y] += c * n
    return tuple((x, n % o.P) for x, n in out.items() if n % o.P)


def V(xs, abc):
    out = Counter()
    k = 0
    for j, x in enumerate(xs):
        for a, n in Vsingle(x, abc):
            c, v = o.sort(xs[:j] + (a,) + xs[j + 1 :])
            if c:
                out[v] += c * (-1) ** k * n
        k += o.odd(x) * (1 + sum(i < 2 for i in abc))
    return {v: n % o.P for v, n in out.items() if n % o.P}


def gen(w, y, e, r, op):
    for k in range(e + 1):
        if op == "scalar" and k or op == "current" and k != 1:
            continue
        for slots in cwr(range(5), e - k):
            if any(slots.count(i) > 1 for i in range(2, 5)):
                continue
            v = remain(w, slots)
            if not v:
                continue
            if op == "scalar":
                for xs in scalar(v, y, r):
                    yield T({xs: 1}, slots)
            if op == "current":
                for abc in cwr(range(5), 3):
                    if any(abc.count(i) > 1 for i in range(2)):
                        continue
                    a = remain(v, abc)
                    if not a:
                        continue
                    for xs in scalar(a, y - 2, r):
                        yield T(V(xs, abc), slots)
            if op == "products":
                for length in range(2, y - 2 * r, 2):
                    for x, a, b in o.options(v, length, k):
                        if b != k:
                            continue
                        for xs in scalar(o.minus(v, a), y - length, r):
                            yield T(product_rel(xs, x, r), slots)


def rank(exe, rows, n):
    if not rows:
        return 0
    v = io.StringIO()
    v.write(f"{o.P} {len(rows)} {n}\n")
    for row in rows:
        v.write(f"{len(row)} ")
        v.write(" ".join(f"{i} {x}" for i, x in row.items()) + "\n")
    return int(subprocess.check_output([exe], input=v.getvalue().encode()))


def operation(w, y, e, r, keys, digest, exe):
    v = []
    for op in ("scalar", "products", "current") if y > 2 * r + 2 else ("scalar",):
        for z in gen(w, y, e, r, op):
            row = {keys[x]: n % o.P for x, n in z.items() if n % o.P}
            if not row:
                continue
            if op == "current":
                # A separate sign check, also for polarized dotted directions.
                u = Counter()
                for xs, b in z.items():
                    for h, n in o.collisions(xs, r).items():
                        u[h] += n * b
                assert not any(k % o.P for k in u.values())
            digest.update(repr(sorted(row.items())).encode("ascii"))
            v.append(row)
    n = rank(exe, v, len(keys))
    return len(v), n


LOSSES = {
    (0, 5): (0,) * 5,
    (1, 4): (40,) * 5,
    (2, 3): (219,) * 5,
    (3, 2): (60,) * 5,
    (4, 1): (4,) * 5,
    (0, 3): (309, 312, 312, 312, 312),
    (1, 2): (4244, 4309, 4314, 4314, 4314),
    (2, 1): (2043, 2075, 2076, 2076, 2076),
    (3, 0): (87, 88, 88, 88, 88),
    (0, 1): (1981, 2133, 2178, 2187, 2188),
    (1, 0): (2712, 2997, 3075, 3088, 3089),
}


def measure(exe, r, s, e, independent):
    w = (s, s, 2 * r - 1 - s, 4 - s, 4 - s)
    y = sum(w) - e
    high = list(o.inputs(w, y, e, r))
    if o.REVERSE:
        high.reverse()
    keys = {tuple(sorted(x)): i for i, x in enumerate(high)}
    assert len(keys) == len(high)
    digest = sha256()
    rows = defaultdict(dict)
    for i, x in enumerate(high):
        if e:
            assert 1 <= len(x) - r <= 3
            # At excess one and length 2r+6 three mergers are possible.
            # Use the direct labelled-plane recursion on this *entire* block.
            col = (o.incidence if independent or y == 2 * r + 6 else o.collisions)(x, r)
            digest.update(repr(sorted(col.items())).encode("ascii"))
            for k, n in col.items():
                rows[k][i] = n
    m = rank(exe, list(rows.values()), len(high))
    bound = len(high) - m
    del rows
    assert bound == LOSSES[s, e][r - 5], (s, e, r, bound)
    if e:
        cols, n = operation(w, y, e, r, keys, digest, exe)
        assert n + {(1, 2): 22, (0, 3): 3}.get((s, e), 0) == bound, (s, e, r, bound, n)
    else:
        cols = n = bound
    print(o.P, r, s, e, y, len(high), m, bound, cols, n, digest.hexdigest(), flush=True)
    for f in (o.t.sortpoly, o.orbit, termr, scalar):
        f.cache_clear()


def main(reverse):
    o.P = o.t.P = 239 if reverse else 251
    o.REVERSE = reverse
    with TemporaryDirectory() as name:
        d = Path(name).resolve()
        replay = recompute.colour
        replay.HERE = HERE
        replay.compile_in(d, ["sparse"])
        print(
            "prime rank dots excess length upper collision_rank defect generated_columns generated_rank sha256"
        )
        for r in range(5, 10):
            for s, e in LOSSES:
                measure(d / "sparse", r, s, e, reverse and r == 5)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--independent"]):
        raise RuntimeError("enable assertions")
    main(bool(sys.argv[1:]))
