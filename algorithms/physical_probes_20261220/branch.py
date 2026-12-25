"""One distinguished dotted slot in the compact highest representation."""

import functools
import itertools
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from flint import fmpq_mat

base = Path(__file__).resolve().parent
sys.path.insert(0, str(base.parent / "su3_primary_20261220"))
from census import branch, label, low
from review import compact


def partitions(n, b):
    if not n:
        yield ()
    for r in range(min(n, b), 0, -1):
        for a in partitions(n - r, r):
            yield (r,) + a


def shape(w):
    return tuple(w.count(i) for i in range(1 + max(w, default=-1)))


def row(t):
    return tuple(j for j, n in enumerate(t) for _ in range(n))


def extend(s, t):
    if s == t:
        yield ()
        return
    v = list(s) + [0] * (len(t) - len(s))
    for j in range(len(t)):
        if v[j] < t[j] and (j == 0 or v[j] < v[j - 1]):
            v[j] += 1
            q = tuple(i for i in v if i)
            for w in extend(q, t):
                yield (j,) + w
            v[j] -= 1


@functools.lru_cache(None)
def dim(s):
    return math.factorial(sum(s)) // math.prod(
        n - l + sum(m > l for m in s[i + 1 :])
        for i, n in enumerate(s)
        for l in range(n)
    )


def dist(w, i):
    return w[:i].count(w[i]) - w[i]


def norm(w):
    h = F(1)
    for i, x in enumerate(w):
        for j, y in enumerate(w[:i]):
            if y > x:
                r = dist(w, i) - dist(w, j)
                assert r > 1
                h *= F(r - 1, r + 1)
    return h


def swap(x, i):
    y = defaultdict(F)
    for w, z in x.items():
        d = dist(w, i + 1) - dist(w, i)
        y[w] += z / d
        if abs(d) > 1:
            y[w[:i] + (w[i + 1], w[i]) + w[i + 2 :]] += z * (1 - F(1, d))
    return {k: v for k, v in y.items() if v}


def contents(w):
    return [dist(w, i) for i in range(len(w))]


def suffix(t, theta, s):
    u = row(theta)
    m = len(u)
    cols = tuple(range(s)) * 2
    paths = [u + w for w in extend(theta, t)]
    if not s:
        assert paths == [u]
        return {u: F(1)}

    # Enforce the suffix Jucys--Murphy content equations by the recursive
    # identity J_(j+1)=s_j J_j s_j+s_j.
    def J(v, j):
        if not j:
            return {}
        w = swap(v, m + j - 1)
        z = swap(J(w, j - 1), m + j - 1)
        for k, x in w.items():
            z[k] = z.get(k, 0) + x
        return z

    mat = fmpq_mat(len(paths) * len(cols), len(paths))
    indices = {w: i for i, w in enumerate(paths)}
    for j, c in enumerate(contents(cols)):
        for i, w in enumerate(paths):
            z = J({w: F(1)}, j)
            z[w] = z.get(w, 0) - c
            for a, b in z.items():
                mat[j * len(paths) + indices[a], i] = str(b)
    r, k = mat.rref()
    assert k == len(paths) - 1
    pivots = [next(j for j in range(len(paths)) if r[i, j]) for i in range(k)]
    (f,) = set(range(len(paths))) - set(pivots)
    x = {paths[f]: F(1)}
    for i, j in enumerate(pivots):
        if r[i, f]:
            x[paths[j]] = -F(str(r[i, f]))
    # Use the actual self-adjoint matrix unit on the first supported word.
    i = min(x)
    a = sum(norm(w) * v * v for w, v in x.items())
    fac = x[i] * norm(i) / a
    x = {w: fac * v for w, v in x.items()}
    for j, c in enumerate(contents(cols)):
        z = J(x, j)
        for w in set(z) | set(x):
            assert z.get(w, 0) == x.get(w, 0) * c
    return x


def sectors():
    import gzip

    data = {
        tuple(a["t"]): a
        for a in json.loads(
            gzip.decompress(
                (base.parent / "frontier_20261220/data/su3-32.json.gz").read_bytes()
            )
        )
    }
    records = {}
    for s in range(5):
        theta = tuple(i - s for i in (5, 4, 4) if i > s)
        y = 9 - s
        d = sum(theta) + 2 * s
        parts = []
        for t in partitions(d, d):
            if len(t) >= 4 and t[3] > 2:
                continue
            b = branch(theta, s, t)
            if not b:
                continue
            assert low(t) <= 26
            a = data[t]
            n = a["C"][y][1]
            r = a["rank_by_sign"][y - 1][1]
            q = a["rank_by_sign"][y][1]
            parts.append((t, b, r, n, q, n - r - q))
        counts = compact((s, s, 5 - s, 4 - s, 4 - s), y)
        assert [sum(b * p[i] for t, b, *p in parts) for i in [1, 0, 2, 3]] == counts[:4]
        assert counts[3:5] == [[1, 1], [0, 0], [143, 142], [0, 0], [1, 1]][s]
        records[s] = dict(theta=theta, parts=parts, counts=counts)
    return records


def coefs(s, data):
    theta = data["theta"]
    delta = (2,) * s
    m = sum(theta)
    d = m + 2 * s
    H = dim(theta) * dim(delta)
    sorted_norm = F(
        H * math.prod(math.factorial(x) for x in theta) * math.factorial(s) ** 2,
        math.factorial(m) * math.factorial(2 * s),
    )
    pieces = {}
    weight = {}
    for t, b, *etc in data["parts"]:
        assert b == 1
        v = suffix(t, theta, s)
        pieces[t] = v
        weight[t] = (
            F(math.comb(d, m) * H, dim(t))
            * sorted_norm
            * sum(norm(w) * x * x for w, x in v.items())
        )
        print(label(t), len(v), weight[t], flush=True)
    assert sum(dim(t) for t in weight) == math.comb(d, m) * H
    marks = {}
    if s:
        for t, v in pieces.items():
            for u, z in pieces.items():
                for p, x in v.items():
                    for q, y in z.items():
                        if p[:-1] != q[:-1]:
                            continue
                        l = shape(p[:-1])
                        key = (t, u, l)
                        a = F(math.comb(d - 1, m) * H, dim(l)) * sorted_norm
                        marks[key] = marks.get(key, 0) + a * x * y * norm(p) * norm(
                            q
                        ) / norm(p[:-1])
        for l in {l for t, u, l in marks}:
            n = {
                t: norm(p) / norm(p[:-1])
                for t, v in pieces.items()
                for p in v
                if shape(p[:-1]) == l
            }
            for t, u in itertools.product(n, repeat=2):
                a = sum(
                    marks.get((t, x, l), 0)
                    * marks.get((x, u, l), 0)
                    / (weight[x] * n[x])
                    for x in n
                )
                assert a == marks.get((t, u, l), 0), (l, t, u, a)
        for t, v in pieces.items():
            tr = sum(
                a * dim(l) * norm(w[:-1]) / norm(w)
                for (i, j, l), a in marks.items()
                if i == j == t
                for w in [next(p for p in v if shape(p[:-1]) == l)]
            )
            assert tr * d == weight[t] * dim(t) * 2 * s
    with open("mark" + str(s), "w") as out:
        print(len(weight), len(marks), file=out)
        for t, x in weight.items():
            print(label(t), x, file=out)
        for (t, u, l), x in marks.items():
            print(label(t), label(u), label(l), x, file=out)
    return {
        label(t): {label(tuple(x + 1 for x in w)): str(a) for w, a in sorted(v.items())}
        for t, v in pieces.items()
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError
    data = sectors()
    with open("jobs", "w") as out:
        for s, x in data.items():
            if not x["counts"][3]:
                continue
            x["extensions"] = coefs(s, x)
            for t, b, r, n, q, h in x["parts"]:
                if h:
                    print(label(t), 9 - s, r, n, q, h, file=out)
    Path("branch.json").write_text(json.dumps(data, indent=1, sort_keys=True) + "\n")
