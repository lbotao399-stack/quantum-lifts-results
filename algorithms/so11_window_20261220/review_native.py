"""Independent native cycle counts, power sums, hook products and rank identities."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import factorial, comb, prod
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
import resource

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "su_windows_20261220"))
from review import decompose, decompositions
from spectrum import cover, weyl


def orbit(q):
    return tuple(sorted(q[:2], reverse=True) + sorted(q[2:], reverse=True))


def digest(b):
    return hashlib.sha256(b).hexdigest()


@cache
def powers(z):
    sym = [1] + [0] * 18
    alt = sym.copy()
    for i in z:
        for j in range(i, 19):
            sym[j] += sym[j - i]
        for j in range(18, i - 1, -1):
            alt[j] += (-1) ** (i - 1) * alt[j - i]
    return sym, alt


@cache
def expansion(y):
    w = defaultdict(Counter)
    for z in decompositions(y):
        a = cover(z)
        b = weyl(z)
        counts = Counter(z)
        f = (
            (-1) ** (y - len(z))
            * factorial(y)
            // prod(i**l * factorial(l) for i, l in counts.items())
        )
        for w0 in product(*(range(i + 1) for i in counts.values())):
            m = (
                f
                * prod(comb(k, r) for k, r in zip(counts.values(), w0))
                * (-1) ** (len(z) - sum(w0))
            )
            u = tuple(i for i, n in zip(counts, w0) for _ in range(n))
            w[u][0] += a * m
            w[u][1] += b * m
    return [(h[0], h[1], *powers(z)) for z, h in w.items() if h[0] or h[1]]


@cache
def native(y, q):
    a, b, r, s, t = q
    cover_count = finite_count = 0
    for v, w, f, g in expansion(y):
        n = f[a] * f[b] * g[r] * g[s] * g[t]
        if n:
            cover_count += n * v
            finite_count += n * w
    assert not cover_count % factorial(y) and not finite_count % factorial(y)
    return cover_count // factorial(y), finite_count // factorial(y)


def verify_shapes(items):
    todo = {
        s
        for d in range(19)
        for s in decompositions(d)
        if (len(s) < 4 or s[3] <= 2) and 2 * d + sum(s[3:]) <= 36
    }
    state = defaultdict(Counter)
    primitive = Counter()
    cols = "cover finite relations cover_out ideal_out ideal_H stable Q0_out H stable_image products stable_products public factors roots".split()
    for item in items:
        t = tuple(item["t"])
        todo.remove(t)
        d = sum(t)
        qs = decompose(t, 36)
        assert qs
        for k, l, n in [
            ("cover", "cover_out", "stable"),
            ("finite", "Q0_out", "H"),
            ("relations", "ideal_out", "ideal_H"),
        ]:
            assert (
                len(item[k]) == len(item[l]) == len(item[n]) == d + 1
                and not item[l][-1]
            )
            for y in range(d + 1):
                assert (
                    item[l][y] >= 0
                    and item[k][y] == item[l][y] + item[l][y - 1] + item[n][y]
                )
        for y in range(d + 1):
            i = item["ideal_H"][y]
            a = item["stable_image"][y]
            h = item["H"][y]
            if y % 2:
                assert not (h or a or item["stable"][y])
            else:
                assert a == item["stable"][y] - i
                assert h - a == (item["ideal_H"][y + 1] if y < d else 0)
            assert item["finite"][y] + item["relations"][y] == item["cover"][y]
            assert a - item["stable_products"][y] == int(
                not t or y in (2, 4, 6, 8, 10) and t == (y,) + (1,) * (d - y)
            )
            values = [(m, item[m][y]) for m in cols if item[m][y]]
            if not values:
                continue
            for q, z in qs.items():
                if q != orbit(q):
                    continue
                r = state[q, y]
                for m, v in values:
                    r[m] += v * z
        if t and t[0] % 2 == 0 and t[0] >= 2 and all(k == 1 for k in t[1:]):
            for q, z in qs.items():
                primitive[q, t[0]] += z
    assert not todo
    print(
        "independent power-sum expansions",
        len(items),
        "native connected",
        len(primitive),
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        flush=True,
    )
    return state, primitive


def stable_test(state, primitive):
    # Exact logarithmic derivative of the signed product using ordinary
    # native weights, before collecting any Weyl or symmetric group orbits.
    deriv = defaultdict(Counter)
    for (q, k), v in primitive.items():
        for m in range(1, 36 // (2 * sum(q) + sum(q[:2])) + 1):
            w = tuple(i * m for i in q)
            deriv[w][m * k] += v * k * (-1) ** ((m - 1) * sum(q[2:]))
    count = 0
    for q in {q for q, y in state}:
        h = Counter()
        for u in product(*(range(i + 1) for i in q)):
            if u not in deriv:
                continue
            r = orbit(tuple(x - y for x, y in zip(q, u)))
            for k, m in deriv[u].items():
                for b in range(0, sum(r) + 1, 2):
                    v = state.get((r, b))
                    if v and v["stable"]:
                        h[b + k] += m * v["stable"]
        for y in range(sum(q) + 1):
            a = state.get((q, y))
            assert h[y] == (a["stable"] * y if a else 0), (q, y, h[y], a)
            count += 1
    print("stable native product tests", count, flush=True)


def main():
    root = ROOT / "data"
    t = gzip.decompress((root / "so11.json.gz").read_bytes())
    b = gzip.decompress((root / "so11.csv.gz").read_bytes())
    s = gzip.decompress((ROOT / "scope.csv.gz").read_bytes())
    result = json.loads((root / "summary.json").read_text())
    assert [digest(z) for z in [t, b, s, (root / "levels.csv").read_bytes()]] == [
        result[k + "_sha256"] for k in ("diagrams", "native", "scope", "levels")
    ]
    a, w = verify_shapes(json.loads(t))
    stable_test(a, w)
    rows = csv.reader(io.StringIO(b.decode()))
    frozen = csv.reader(io.StringIO(s.decode()))
    head = next(rows)
    assert head[:8] == next(frozen)
    cols = "cover finite relations cover_out ideal_out ideal_H stable IN Q0_out H stable_image products stable_products".split()
    missing = Counter()
    lev = defaultdict(Counter)
    charge = Counter()
    prev = {}
    count = 0
    for src, line in zip(frozen, rows, strict=True):
        assert line[:8] == src and len(line) == len(head)
        j, l, m, i, h, k, y, sign, *r = map(int, line)
        q = (l, m, i, h, k)
        z = orbit(q)
        assert j == 2 * sum(q) + l + m and sign == 1
        v = a.get((z, y), missing)
        assert native(y, z) == tuple(r[:2])
        for name, value in zip(cols, r):
            if name == "IN":
                assert value == prev.get(q, 0)
            else:
                assert value == v[name]
        prev[q] = v["Q0_out"]

        def parent(a0, b0, col):
            u = (l - a0, m - b0, i, h, k)
            if min(u) < 0 or not sum(u):
                return 0
            return a.get((orbit(u), y), missing)[col]

        def quotient(*cs):
            val = der = 0
            for col, sig in cs:
                val += sig * v[col]
                der += sig * (parent(1, 0, col) + parent(0, 1, col) - parent(1, 1, col))
            return val, val - der

        A = ("H", 1)
        B = ("stable_image", -1)
        C = ("products", -1)
        E = ("stable_products", 1)
        for idx, (col, _) in enumerate((A, B, C, E)):
            u0, u1 = quotient((col, 1))
            assert u0 - u1 == r[13 + idx]
        x = quotient(A, B, C, E)
        direct = quotient(A, B, C, E, ("public", -1))
        closed = quotient(A, B, C, E, ("factors", -1))
        assert r[17:] == [
            quotient(A, B)[0],
            *quotient(A, C),
            *x,
            v["public"],
            v["factors"],
            direct[0],
            closed[0],
            direct[1],
            closed[1],
            v["roots"],
        ]
        d = lev[j]
        d.update(dict(zip(head[8:], r)))
        d["blocks"] += 1
        d["nonzero_blocks"] += v["H"] > 0
        d["zero_cochains"] += not v["finite"]
        charge[q] += v["H"]
        count += 1
    assert not any(prev.values()) and count == 219464 and len(charge) == 15834
    for q, n in charge.items():
        d = lev[2 * sum(q) + sum(q[:2])]
        d["charges"] += 1
        d["nonzero_charges"] += n > 0
    totals = Counter()
    for j, row in enumerate(csv.DictReader((root / "levels.csv").open())):
        assert j == int(row.pop("j"))
        assert Counter({k: int(v) for k, v in row.items()}) == lev[j]
        totals.update(lev[j])
    assert j == 36 and dict(totals) == result["totals"]
    print(
        "native colour, derivatives, intersections, known and level checks",
        count,
        "passed",
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
