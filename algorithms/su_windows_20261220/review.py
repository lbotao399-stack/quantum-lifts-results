"""Independent integer review of the weight expansion and finite census."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product, permutations
from math import factorial, prod
import csv
import gzip
import hashlib
import json
from pathlib import Path
import argparse

HOME = Path(__file__).resolve().parent
DATA = HOME / "data"
RAW = HOME.parent / "su_full_jet_census_20261206" / "data"


def decompositions(n, a=1):
    if n == 0:
        yield ()
    for k in range(a, n + 1):
        for v in decompositions(n - k, k):
            yield v + (k,)


@cache
def powers(c):
    if not c:
        return {(0, 0, 0, 0, 0): 1}
    out = Counter()
    for q, v in powers(c[:-1]).items():
        for i, qi in enumerate(q):
            out[q[:i] + (qi + c[-1],) + q[i + 1 :]] += v * (
                -1 if i < 2 and c[-1] % 2 == 0 else 1
            )
    return out


@cache
def assign(c, l):
    # Coefficient of the product of ordinary power sums.
    if not c:
        return int(not l)
    if not l or c[0] > l[0]:
        return 0
    s = 0
    for i, d in enumerate(l):
        if d < c[0]:
            break
        u = l[:i] + (d - c[0],) + l[i + 1 :]
        s += assign(c[1:], tuple(sorted((x for x in u if x), reverse=True)))
    return s


@cache
def alternant(t):
    n = len(t)
    m = Counter()
    for p in permutations(range(n)):
        a = tuple(u - i + j for i, (u, j) in enumerate(zip(t, p)))
        if min(a, default=0) < 0:
            continue
        z = tuple(sorted((x for x in a if x), reverse=True))
        inv = sum(sum(j > k for k in p[i + 1 :]) for i, j in enumerate(p))
        m[z] += (-1) ** inv
    return {k: v for k, v in m.items() if v}


def evaluate(t, c):
    h = len(t)
    sig = 1
    if h and h > t[0]:
        t = tuple(sum(x >= i for x in t) for i in range(1, t[0] + 1))
        sig = (-1) ** (sum(c) - len(c))
    return sig * sum(v * assign(c, l) for l, v in alternant(t).items())


@cache
def orbit_terms(c, cap):
    # Save one representative of each S2 x S3 orbit.
    z = prod(k**m * factorial(m) for k, m in Counter(c).items())
    w = factorial(sum(c)) // z
    return [
        (q, v * w)
        for q, v in powers(c).items()
        if q[0] >= q[1]
        and q[2] >= q[3] >= q[4]
        and 2 * sum(c) + q[0] + q[1] <= cap
        and v
    ]


def decompose(t, cap):
    n = sum(t)
    total = Counter()
    for c in decompositions(n):
        r = evaluate(t, c)
        if r:
            for q, v in orbit_terms(c, cap):
                total[q] += r * v
    out = {}
    for q, m in total.items():
        if not m:
            continue
        v, d = divmod(m, factorial(n))
        assert v > 0 and not d
        for first in set(permutations(q[:2])):
            for last in set(permutations(q[2:])):
                out[first + last] = v
    return out


def complete(N):
    cap = {3: 30, 4: 28}[N]
    stem = f"su{N}"
    raw = gzip.decompress((DATA / (stem + ".json.gz")).read_bytes())
    text = gzip.decompress((DATA / (stem + ".csv.gz")).read_bytes())
    summary = json.loads((DATA / (stem + "-summary.json")).read_text())
    assert hashlib.sha256(raw).hexdigest() == summary["diagram_sha256"]
    assert hashlib.sha256(text).hexdigest() == summary["csv_sha256"]
    rows = {tuple(r["t"]): r for r in json.loads(raw)}
    allq = {
        q
        for a in range(cap // 3 + 1)
        for b in range((cap - 3 * a) // 3 + 1)
        for u in [(cap - 3 * a - 3 * b) // 2]
        for i in range(u + 1)
        for j in range(u - i + 1)
        for k in range(u - i - j + 1)
        for q in [(a, b, i, j, k)]
    }
    out = defaultdict(lambda: [0] * 4)
    seen = set()
    base = 0
    if N == 3:
        h11 = []
        for k in range(5):
            item = lambda i, j: (i, j) + ((k,) if k else ())
            h11.append(rows[item(7, 4)]["H"][11])
            if k <= 3:
                for i, j in [(6, 4), (7, 3)]:
                    assert (rows[item(i, j)]["H"] + [0])[11] == 0
        assert h11 == [1, 3, 4, 3, 1]
        assert rows[7, 4, 4]["H"][8:12] == [1, 5, 5, 1]
        assert rows[2, 2, 2, 2, 2]["H"][7] == 1
        assert rows[2, 2, 2, 2, 2, 2]["H"][7] == 0
    else:
        assert rows[4, 2, 2, 2, 2]["H"][9] == 9
        assert rows[4, 2, 2, 2, 2]["stable"][9] == 8
    for n in range(cap // 2 + 1):
        for t in decompositions(n):
            m = decompose(t, cap)
            if not m:
                assert t not in rows
                continue
            seen.add(t)
            r = rows[t]
            assert all(
                len(r[k]) == n + 1 for k in ["C", "H", "ranks", "stable", "products"]
            )
            assert r["ranks"][-1] == 0
            euler = [0, 0]
            for y, (pos, neg) in enumerate(r["C"]):
                h = r["H"][y]
                stable = r["stable"][y]
                prod = r["products"][y]
                assert h == pos + neg - r["ranks"][y] - r["ranks"][y - 1]
                assert min(h, r["ranks"][y], pos, neg) >= 0
                deficit = 0
                if (
                    N == 3
                    and y == 7
                    and len(t) >= 5
                    and min(t[:5]) >= 2
                    and max(t) <= 3
                    and max(t[5:], default=0) < 2
                ):
                    deficit = 1
                if N == 4 and y == 9 and t == (4, 2, 2, 2, 2):
                    deficit = 1
                negative = int(N == 3 and y == 10 and t == (7, 4, 4))
                assert h - stable == deficit + negative
                single = int(2 <= y <= N and t and t[0] == y and len(t) == n - y + 1)
                assert stable - prod == single + int(n == 0)
                if h > stable:
                    cert = r["routes"][str(y)]["complement"]
                    rep = cert["representative"]
                    dual = cert["functional"]
                    assert len(cert["dual"]) == h and cert["dual"][cert["index"]] == 1
                    assert len(rep) == len(dual)
                    assert sum(len(piece["values"]) for piece in rep) == pos + neg
                    pairing = 0
                    for first, last in zip(rep, dual, strict=True):
                        assert first["signature"] == last["signature"]
                        pairing += sum(
                            x * z
                            for x, z in zip(
                                first["values"], last["values"], strict=True
                            )
                        )
                    assert pairing % 251 == 1
                if y < n and stable:
                    route = r["routes"][str(y)]
                    assert (
                        route["rank"]
                        == sum(len(js) for s, a, i, js in route["parents"])
                        == stable
                    )
                    for s, a, i, js in route["parents"]:
                        s = tuple(s)
                        l = n - sum(s)
                        assert all(
                            x >= z >= w
                            for x, z, w in zip(
                                t, s + (0,) * (len(t) - len(s)), t[1:] + (0,)
                            )
                        )
                        assert (a == "T" and l == 1 and i == 0) or (
                            a == "M" and 2 <= l <= N
                        )
                        parent = rows[s]["stable"][y - int(a == "M") * l]
                        assert (
                            js == sorted(set(js)) and min(js) >= 0 and max(js) < parent
                        )
                for k, c in enumerate([pos, neg]):
                    good = k == y % 2
                    v = [
                        c,
                        h - negative if good else negative,
                        stable if good else 0,
                        prod if good else 0,
                    ]
                    euler[k] += (-1) ** y * (c - v[1])
                    assert c >= v[1] >= v[2] >= v[3] >= 0
                    if c:
                        for q, mult in m.items():
                            d = out[q, y, (-1) ** k]
                            for l in range(4):
                                d[l] += mult * v[l]
                            base += 1
            assert euler == [0, 0], (t, euler)
    assert seen == rows.keys() and len(json.loads(raw)) == len(seen)
    items = list(csv.reader(text.decode().splitlines()))
    original = csv.reader(
        gzip.decompress((RAW / (stem + "-cochains.csv.gz")).read_bytes())
        .decode()
        .splitlines()
    )
    next(original)
    count = Counter()
    visited = set()
    nonzero = set()
    for row, archive in zip(items[1:], original, strict=True):
        assert row[:12] == archive
        (
            n,
            j,
            a,
            b,
            i,
            k,
            l,
            y,
            e,
            sc,
            fc,
            rel,
            ink,
            outk,
            h,
            s,
            p,
            tt,
            ts,
            tp,
            f,
            g,
            z,
        ) = map(int, row)
        q = (a, b, i, k, l)
        assert (
            q in allq
            and 0 <= y <= sum(q)
            and e in (-1, 1)
            and n == N
            and j == 3 * (a + b) + 2 * (i + k + l)
        )
        assert (
            sc - fc == rel and fc == h + ink + outk and min(ink, outk, fc, h, rel) >= 0
        )
        assert (q, y, e) not in visited
        visited.add((q, y, e))
        assert out[q, y, e] == [fc, h, s, p]
        bnd = 0
        for hgt in range(y + 1, sum(q) + 1):
            c, v, _, _ = out[q, hgt, e]
            bnd += (-1) ** (hgt - y - 1) * (c - v)
        assert bnd == outk
        # Dotted quotient via multiplication by the two finite differences.
        for col, target in [(1, h - tt), (2, s - ts), (3, p - tp)]:
            if not j:
                continue
            rank = 0
            for r0, r1 in product([0, 1], repeat=2):
                w = (a - r0, b - r1, i, k, l)
                if w in allq and any(w):
                    rank += (-1) ** (r0 + r1) * out[w, y, e][col]
            assert rank == target and rank >= 0
        assert (f, g, z) == (h - s, h - p, h - tt - p + tp)
        if h:
            nonzero.add(q)
        for key, v in zip(
            [
                "blocks",
                "zero_cochains",
                "finite",
                "relations",
                "nonzero_blocks",
                "classical",
                "stable",
                "proper",
                "translations",
                "translation_product_intersection",
                "translation_stable_intersection",
                "outside_stable",
                "outside_proper",
                "joint_quotient",
            ],
            [1, int(fc == 0), fc, rel, int(h > 0), h, s, p, tt, tp, ts, f, g, z],
        ):
            count[key] += v
    assert len(visited) == sum(2 * (sum(q) + 1) for q in allq)
    count.update(charges=len(allq), nonzero_charges=len(nonzero), diagrams=len(rows))
    assert {k: v for k, v in summary.items() if isinstance(v, int)} == dict(count)
    print(
        "verified SU",
        N,
        "diagrams",
        len(seen),
        "weight contributions",
        base,
        "parity blocks",
        len(visited),
        "charges",
        len(allq),
    )
    print(
        "cohomology",
        count["classical"],
        "excess",
        count["outside_stable"],
        "joint quotient",
        count["joint_quotient"],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--colours", type=int, choices=[3, 4])
    args = p.parse_args()
    print("review.py", hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    for N in [args.colours] if args.colours else [3, 4]:
        complete(N)
        powers.cache_clear()
        orbit_terms.cache_clear()
