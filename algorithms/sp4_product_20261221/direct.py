"""Expand every word, act, and only then pair. No inverse cut search."""

from conventions import ALG
import packed_rank as k
import q1_sp as q
from fractions import Fraction as Q
from collections import Counter
from sp3_verify import q_word_literal, canonical_literal as can
from time import process_time
import json
import resource
import gzip


def scale_row(row, op):
    s = Counter()
    for w, n in row.items():
        for v, r in op(w):
            if r:
                s[v] += n * r
    return {v: n for v, n in s.items() if n}


def forward(w):
    row = {k.decode_word(t): n for t, n in w.items()}

    def report(tag, h):
        print(
            tag,
            len(h),
            max(map(abs, h.values()), default=0),
            round(process_time(), 2),
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            flush=True,
        )

    report("src", row)
    assert not scale_row(row, q_word_literal)

    def loop(w):
        for v, b in q.Q1_multi(w, 8, "Sp").items():
            n, h = can(v)
            if n:
                assert (b * 2).denominator == 1
                yield h, n * int(b * 2)

    a = scale_row(row, loop)
    report("twice first", a)

    def act(f, d):
        def one(w):
            prev = 0
            for i, t in enumerate(w):
                for j, (a, b, s) in enumerate(t):
                    if f in s:
                        h = (a + (d == 0), b + (d == 1), tuple(l for l in s if l != f))
                        n, u = can(w[:i] + (t[:j] + (h,) + t[j + 1 :],) + w[i + 1 :])
                        yield u, h[d] * (-1) ** (prev + len(s) + s.index(f)) * n
                    prev += (1 + len(s)) % 2

        return one

    for f, d in ((2, 1), (2, 0), (1, 1), (1, 0)):
        a = scale_row(a, act(f, d))
        report((f, d), a)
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
    return sum(
        Q(n) * a.get(word[i], 0) / 2 for i, n in src["detectors"][0]["coefficients"]
    )
