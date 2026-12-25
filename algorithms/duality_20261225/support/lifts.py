"""Check every positive-order destination of the lowest copy and its reverse currents."""

import csv
import gzip
from character import ALG, table
from charges import blocks


def changes(r, n):
    w = (2 * r - 2 - n, 3 - n, 3 - n, 1 + n, 1 + n)
    yield w
    for i in range(3):
        for j in (3, 4):
            u = list(w)
            u[i] += 1
            u[j] -= 1
            yield tuple(u)


def small(r):
    name = "so7_sp3_window_20261221" if r == 3 else "so9_sp4_window_20261221"
    path = ALG / name / "data/native.csv.gz"
    after = {}
    with gzip.open(path, "rt") as f:
        rows = csv.reader(f)
        next(rows)
        for row in rows:
            j, p, q, x, y, z, length, *dims = map(int, row)
            if 2 * r + 1 <= length <= 2 * r + 3 and x + y + z + p + q == length + 2:
                key = (x, y, z, p, q)
                assert key not in after
                after[key] = tuple(dims[4:6])
    for n in (1, 2, 3):
        y = 2 * r + 4 - n
        v = []
        for w in changes(r, n):
            h = sum(
                m * blocks.multiplicity(t, w)
                for (t, length), (_, m) in table(r).items()
                if length == y and sum(t) == y + 2
            )
            b, c = after.get(w, (0, 0))
            assert h == b and (n == 1 or c == h), (r, n, w, h, b, c)
            v.append(h)
        print(
            "small", r, "order from orthogonal", n, "length", y, "injective ranks", *v
        )


def bottoms(r):
    # The lowering test for a right singlet at the proposed flavour highest.
    v = []
    for p in range(5):
        t = (2 * r - 1 - p, 4 - p, 4 - p) + (2,) * p
        if t[2] < 0 or any(u < w for u, w in zip(t, t[1:])):
            continue
        y = sum(t) - 2
        v.append((p, t, y))
    assert [p for p, t, y in v] == [0, 1, 2]
    assert [y for _, t, y in v] == [2 * r + 5, 2 * r + 4, 2 * r + 3]
    assert all(y % 2 for p, t, y in v if p >= 2)
    for n in (1, 2, 3):
        for w in changes(r, n):
            x = w[:3]
            j = 2 * sum(w) + sum(w[3:])
            cost = sum(x) - max(x) + sum(w[3:])
            assert j in (4 * r + 13, 4 * r + 14) and cost <= 8


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for r in range(3, 21):
        bottoms(r)
        if r <= 4:
            small(r)
    print("lowest labels and all seven weight tests through rank 20")
