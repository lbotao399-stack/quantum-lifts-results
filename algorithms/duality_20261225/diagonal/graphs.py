"""Graph restrictions for the scalar-origin residue. All ranks over Q."""

from collections import Counter
from math import prod
from flint import fmpz_mat
from origin import words, label, weights, pairs, rotate, rotation


def getlist(B):
    return [tuple(sorted(w + ((1, 1, 1, 0, 0),) * (B - 8))) for w in words(0, 2)]


def graphinfo(w, Y, i):
    # Graph determinant character to the power r-i.
    r = w.count((1, 1, 1, 0, 0))
    left = r - i
    d = Y - len(w) + r - 2 * i
    c = Counter(t for t in w if t != (1, 1, 1, 0, 0))
    double = [label(t) for t, m in c.items() if m == 2 and sum(t[:3]) == 2]
    species = [t for t in c if label(t) not in double]
    dims = (d,) + tuple(c[t] for t in species)
    cols = [x for x in weights(dims) if (sum(x) + left + len(double)) % 2 == 0]
    rows = []
    best = 0
    for y in cols:
        rest = tuple(
            sorted(
                double
                + [label(t) for k, t in zip(y[1:], species) for _ in range(k)]
                + ["123"] * left
            )
        )
        M = max(len(rest) - 2 * pairs(rest, False) - 1, 0)
        best = max(best, M)
        if y[0] < M:
            rows.append(y)
    if not rows:
        return 0, d, best, len(rows)

    def entry(x, y):
        return (1 << sum(dims)) * (x == y) + 2 * prod(
            rotate(n, i, j) for n, i, j in zip(dims, x, y)
        )

    m = fmpz_mat([[entry(x, y) for x in cols] for y in rows])
    return len(rows) - m.rank(), d, best, len(rows)


def test(Y):
    total = [0] * 8
    rows = 0
    for w in getlist(8):
        r = w.count((1, 1, 1, 0, 0))
        D = Y - len(w)
        assert D >= len(w) - 2
        z = [graphinfo(w, Y, i) for i in range(r + 1)]
        # The next step introduces a final pairing with no fields on the graph.
        assert D - r + 1 >= 3 * z[-1][2] - 1
        terms = [x[0] for x in z]
        direct, size = rotation(w, Y)
        assert direct == sum(terms)
        rows += size
        for i, x in enumerate(terms):
            total[i] += x
        if Y != 20:
            continue
        masks = tuple(
            sorted(sum(t[j] << j for j in range(3)) for t in w if t != (1, 1, 1, 0, 0))
        )
        print("External masks, field degree, graph deficits", masks, r, terms)
    assert (
        len(getlist(8)) == 12 and sum(total) == (14, 4, 1, 0, 0)[Y - 20] and rows == 691
    )
    if Y == 20:
        assert total == [10, 3, 1, 0, 0, 0, 0, 0]
    print("Length, rows, deficits by pairing degree, sum", Y, rows, total, sum(total))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    for Y in range(20, 25):
        test(Y)
