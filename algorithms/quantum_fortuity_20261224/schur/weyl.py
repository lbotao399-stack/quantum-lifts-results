"""Two independent Weyl projections of the physical Schur letter integral."""

from collections import Counter
from functools import cache
from itertools import permutations
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from so_hl import denominator, vector, partitions, character  # noqa: E402


def clean(x):
    return {k: c for k, c in x.items() if c}


def fold(w):
    return tuple(sorted(map(abs, w)))


@cache
def symmetric(n, d):
    # Complete homogeneous character of the defining SO(n) representation.
    cols = vector(n)
    ans = [Counter() for _ in range(d + 1)]
    ans[0][(0,) * (n // 2)] = 1
    for k in cols:
        for i in range(1, d + 1):
            for w, c in ans[i - 1].items():
                ans[i][tuple(x + y for x, y in zip(w, k))] += c
    assert sum(ans[d].values()) == comb(n + d - 1, d)
    return ans[d]


@cache
def projected(n, b):
    return clean(
        collect(
            (fold(k), c) for k, c in denominator(n).items() if sum(map(abs, k)) <= b
        )
    )


def collect(p):
    o = Counter()
    for k, v in p:
        o[k] += v
    return o


@cache
def invariant(n, parts, w):
    # Coefficient at a gauge weight. The product is invariant under the full signed group.
    s = sum(parts)
    if sum(w) > s or (n % 2 == 0 and (s - sum(w)) % 2):
        return 0
    if not parts:
        return int(not any(w))
    if len(parts) == 1:
        return symmetric(n, parts[0]).get(w, 0)
    total = 0
    for v, c in symmetric(n, parts[0]).items():
        u = fold(tuple(x + y for x, y in zip(w, v)))
        total += c * invariant(n, parts[1:], u)
    return total


@cache
def haar(n, parts):
    return sum(c * invariant(n, parts, w) for w, c in projected(n, sum(parts)).items())


@cache
def flavour(lam):
    # Signed permutations of rho. At most one sign can flip, on the value 1.
    m = len(lam)
    rho = tuple(range(m, 0, -1))
    weights = Counter()
    for p in permutations(rho):
        sign = (-1) ** sum(i < j for t, i in enumerate(p) for j in p[t + 1 :])
        a = tuple(x + y - z for x, y, z in zip(lam, rho, p))
        if sum(map(abs, a)) <= sum(lam) + 2:
            weights[fold(a)] += sign
        i = p.index(1)
        b = a[:i] + (a[i] + 2,) + a[i + 1 :]
        if min(b) >= 0:
            weights[fold(b)] -= sign
    return clean(weights)


def project(lam, s):
    # 2h = |lambda|+2. The old flavour torus is embedded in the quark pairs.
    n = len(lam) + 2 + s
    extra = 2 * s
    out = Counter()
    for w, c in flavour(lam).items():

        def add(label, parts, factor):
            shape = tuple(sorted(i for i in parts if i))
            out[label] += c * factor * haar(n, shape)

        gap = sum(lam) + 2 - sum(w)
        if not gap:
            add("pure", w, 1)
            continue
        assert gap == 2
        # Two adjoint gauginos at weight 1. Adjoint = V tensor V minus Sym^2 V.
        add("vector", w + (1, 1), -2)
        add("vector", w + (2,), 2)
        for i, t in enumerate(w):
            rem = w[:i] + w[i + 1 :]
            # One extra pair of opposite weights or one derivative on a quark.
            add("pure", rem + (t + 1, 1), 1)
            if t:
                add("derivative", rem + (t - 1, 1), 1)
        # Uncharged quark components after restricting the flavour torus.
        if extra:
            add("pure", w + (2,), extra)
            add("pure", w + (1, 1), comb(extra, 2))
    return tuple(out[k] for k in ("pure", "derivative", "vector"))


def check():
    for m in range(3, 8):
        n = m + 2
        count = 0
        for v in partitions(m, 3, 3):
            lam = tuple(2 * i + 1 for i in v)
            vals = [project(lam, s) for s in range(3)]
            assert vals == [(0, 0, -2), (0, 0, 0), (0, 0, 0)], (lam, vals)
            count += 1
        print(
            "SO",
            n,
            count,
            "representations, first dimension",
            character((1,) * m, [2] * m),
            "max 2h",
            n + 6,
            flush=True,
        )
        invariant.cache_clear()
    print("Pure hypermultiplet, derivative and vector contributions per representation")
    print("Original rank 0 0 -2, one and two additional colours 0 0 0")


if __name__ == "__main__":
    check()
