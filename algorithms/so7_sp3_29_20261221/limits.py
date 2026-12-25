"""Checks shared by the two resolutions. Counts are Taylor multiplicities."""

from collections import Counter


def vertical(t, u):
    return len(t) <= len(u) and all(
        x - y in (0, 1) for x, y in zip(u, t + (0,) * len(u))
    )


def read(s):
    return tuple(ord(i) - 64 for i in s)


def twice(text, length, total, top, lr):
    expected = {
        12: {"FDD": (182, 1, 17), "EED": (98, 3, 10), "EDDA": (239, 5, 18)},
        10: {"CBBBBA": (25, 0, 2), "CCBBB": (23, 0, 2), "DBBBB": (35, 0, 2)},
    }[length]
    ranks = Counter()
    for line in text.splitlines():
        v = line.split()
        assert v[0] == "raw"
        t = read(v[1])
        m, h, r = (int(v[v.index(k) + 1]) for k in ("columns", "closed", "open"))
        assert (m, h, r) == expected.pop(v[1])
        assert sum(t) == length + 2
        # A single hook of excess two with scalar complement.
        one = sum(
            n * dict(lr(u, (length - sum(u), 1, 1))).get(t, 0)
            for u, n in top.items()
            if n and sum(u) in range(8, length, 2)
        )
        assert total[t, 0, 2] == one + h
        ranks[t] = r
        print(v[1], "columns", m, "single", one, "double", h, "residual rank", r)
    assert not expected
    return ranks
