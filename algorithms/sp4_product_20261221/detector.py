"""Pull the frozen omega separator through the four returns and the native pair."""

from conventions import ALG
from collections import defaultdict
from fractions import Fraction as Q
import json
import gzip
import super_transport as sp
from sp3_verify import canonical_literal as can
import q1_sp as q
import packed_rank as k


def pull(row, f, d):
    # enumerate all possible input words using inverse letter replacements
    cand = set()
    for w in row:
        for i, t in enumerate(w):
            for j, (a, b, s) in enumerate(t):
                if f not in s and (a, b)[d] > 0:
                    u = (a - (d == 0), b - (d == 1), tuple(sorted(s + (f,))))
                    n, h = can(w[:i] + (t[:j] + (u,) + t[j + 1 :],) + w[i + 1 :])
                    if n:
                        cand.add(h)
    out = {}
    for w in cand:
        z = sp.apply({w: 1}, f, d, True)
        h = sum(row.get(v, 0) * c for v, c in z.items())
        if h:
            out[w] = h
    return out


def detector():
    src = json.load(
        gzip.open(
            ALG
            / "sp4_discovery_20261204/certificates/sp4_classical_20261204/quotient.json.gz"
        )
    )
    word = [
        tuple(tuple((a, b, tuple(s)) for a, b, s in v) for v in w)
        for w in src["detector_coordinate_words"]
    ]
    row = {word[i]: Q(n) for i, n in src["detectors"][0]["coefficients"]}
    assert len(row) == 55 and all(can(w) == (1, w) for w in row)
    for f, d in ((1, 0), (1, 1), (2, 0), (2, 1)):
        row = pull(row, f, d)
        print("pull", f, d, len(row))
    return row


def layouts(w):
    # colour changes by either a split, join, reversal or empty circle
    slots = [(i, j) for i, t in enumerate(w) for j in range(len(t))]
    ids = tuple(
        tuple(k for k, (i, j) in enumerate(slots) if i == h) for h in range(len(w))
    )
    marked = {k for k, (i, j) in enumerate(slots) if any(w[i][j][:2])}
    for h, (p, u) in enumerate(slots):
        y = ids[p]
        for s, v in slots[h:]:
            z = ids[s]
            if not marked <= {y[u - 1], y[u], z[v - 1], z[v]}:
                continue
            rest = tuple(ids[h] for h in range(len(w)) if h not in (p, s))
            if p == s:
                yield rest + tuple(t for t in (y[:u] + y[v:], y[u:v]) if t)
                yield rest + (y[:u] + y[u:v][::-1] + y[v:],)
            else:
                z = z[v:] + z[:v]
                yield rest + (y[:u] + z + y[u:],)
                yield rest + (y[:u] + z[::-1] + y[u:],)


def preimage(row):
    p = defaultdict(set)
    for a in k.SUBSETS:
        for b in k.SUBSETS:
            for n, x, y in q.pair_rule(a, b):
                if n:
                    p[x, y].add(((0, 0, a), (0, 0, b)))
    cand = set()
    for w in row:
        flat = [l for t in w for l in t]
        if any(a + b > 1 for a, b, s in flat):
            continue
        i, j = [k for k, l in enumerate(flat) if any(l[:2])]
        x, y = flat[i], flat[j]
        for seq in layouts(w):
            if any(len(t) == 1 for t in seq):
                continue
            for a, b in p[x, y]:
                flat[i], flat[j] = a, b
                n, h = can(tuple(tuple(flat[k] for k in t) for t in seq))
                if n:
                    cand.add(h)
    return cand


def trans(row, candidates):
    h = {}
    for w in sorted(candidates):
        z = 0
        for v, n in q.Q1_multi(w, 8, "Sp").items():
            s, t = can(v)
            if s:
                z += n * s * row.get(t, 0)
        if z:
            h[k.encode_word(w)] = z
    return h


def reverse():
    h = detector()
    W = preimage(h)
    row = trans(h, W)
    print("reversed candidates and support", len(W), len(row), flush=True)
    assert len(row) == 2567
    return row
