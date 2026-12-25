"""Highest component before any colour identities are imposed."""

from collections import Counter

from pairing import terms3


def add(d, w, c):
    t = []
    for s in w:
        n = sum(i >= 4 for i in s)
        m = 0
        y = []
        for j, x in enumerate(s):
            y.append((s[j:] + s[:j], (-1) ** (m * (n - m))))
            m += x >= 4
        u, p = min(y)
        if (u, -p) in y:
            return
        c *= p
        if n % 2:
            for a, b in t:
                if a == u:
                    return
                if a > u and b % 2:
                    c = -c
        t.append((u, n))
    d[tuple(sorted(a for a, b in t))] += c


def source():
    src = Counter()
    for v, w in terms3():
        assert len(sum(w, ())) == 10
        add(src, w, v)
    assert sum(bool(v) for v in src.values()) == 6139
    return src


def charge(s):
    d = Counter()
    for w, c in s.items():
        sign = (-1) ** (
            10 + sum(n * (n - 1) // 2 for t in w for n in [sum(i >= 4 for i in t)])
        )
        add(d, tuple(t[::-1] for t in w), sign * c)
    return d


def flavour(s, i, j):
    d = Counter()
    for w, c in s.items():
        for a, t in enumerate(w):
            for b, x in enumerate(t):
                if x == j:
                    y, v = i, 1
                elif x == 4 + i:
                    y, v = 4 + j, -1
                else:
                    continue
                add(d, w[:a] + (t[:b] + (y,) + t[b + 1 :],) + w[a + 1 :], v * c)
    return d


def check():
    s = source()
    t = charge(s)
    t.update(s)
    assert not any(t.values())
    for i in [0, 1]:
        d = flavour(s, i, i + 1)
        assert not any(d.values())
    print("Classical polynomial C=-1, killed by both raising operations", len(s))
