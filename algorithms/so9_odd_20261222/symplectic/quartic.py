"""Translate the quartic in the terms with one merged pair of blocks."""

from itertools import combinations_with_replacement as multisets
from collections import defaultdict
from flint import nmod_mat

slots = range(3)
pairs = list(multisets(slots, 2))


def run():
    rows = defaultdict(dict)

    n = 0
    for q in multisets(pairs, 5):
        for x in slots:
            col = defaultdict(int)
            for i in range(5):
                for j in range(i + 1, 5):
                    r = q[:i] + q[i + 1 : j] + q[j + 1 :]
                    a = tuple(sorted(q[i] + q[j]))
                    key = tuple(sorted(a + (x,)))
                    col[(r, key, x)] += 5
                    for h in key:
                        col[(r, key, h)] -= 1
            for k, c in col.items():
                if c:
                    rows[k][n] = c
            n += 1
    assert (n, len(rows)) == (756, 2352)
    for p in (251, 239):
        A = nmod_mat(len(rows), n, p)
        for i, m in enumerate(rows.values()):
            for j, a in m.items():
                A[i, j] = a
        rank = A.rank()
        assert rank == 678 and n - rank == 78
        print(p, "quartic and three quadratics", len(rows), n, rank, n - rank)


if __name__ == "__main__":
    run()
