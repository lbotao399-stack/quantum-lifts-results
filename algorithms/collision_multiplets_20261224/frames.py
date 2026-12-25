"""Second excitation, direct simultaneous Weyl averages in integral coroot frames."""

from collections import Counter
from itertools import product
from math import comb, prod
from pathlib import Path
import sys
import numpy as np
from flint import fmpz, nmod_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "su3_lower_20261224"))
from walls import pairs  # noqa: E402

PRIME = 1000003


def transform(n, x, y):
    # Row i, column j. Traceless exponent i, second global coordinate exponent j.
    a, b = x
    c, d = y

    def value(i, j):
        return (
            sum(
                comb(n - j, i - k)
                * comb(j, k)
                * a ** (n - j - i + k)
                * b ** (j - k)
                * c ** (i - k)
                * d**k
                for k in range(max(0, i - n + j), min(i, j) + 1)
            )
            % PRIME
        )

    return np.array(
        [[value(i, j) for j in range(n + 1)] for i in range(n + 1)], dtype=np.int64
    )


def test(g, word, r, Y):
    w = word.split() + ["123"] * r
    assert all(sum(str(i) in t for t in w) == r + 4 for i in (2, 3))
    assert sum("1" not in t for t in w) == 3
    assert all(sum(dot in t for t in w) == 1 for dot in "+-")
    c = Counter(w)
    det = tuple(t for t, k in c.items() if k == 2 and len(t.rstrip("+-")) % 2 == 0)
    names = [t for t in c if t not in det]
    dims = [Y - len(w)] + [c[t] for t in names]
    rows = []
    for v in product(*(range(t + 1) for t in dims[1:])):
        if (
            g == 3
            and "1+" in names
            and "1-" in names
            and v[names.index("1+")] == v[names.index("1-")]
        ):
            continue
        trace = tuple(
            sorted(
                det + tuple(t for t, n in zip(names, v, strict=True) for _ in range(n))
            )
        )
        bound = len(trace) - 2 * pairs(trace, g == 3)
        rows.extend((i,) + v for i in range(bound % 2, bound, 2))
    assert rows and max(i[0] for i in rows) <= dims[0]
    weights = np.array(rows)

    def rotate(x):
        i, j = x
        return j - i, (g // 2) * (j - i) - j

    # A deterministic subset of columns suffices to exhibit a full row minor.
    width = prod(d + 1 for d in dims)
    keep = min(width, (2 if g == 3 else 4) * len(rows))
    chosen = np.asarray([(i * 1000003) % width for i in range(keep)])
    assert len(set(chosen)) == keep
    coordinates = np.unravel_index(chosen, tuple(d + 1 for d in dims))
    blocks = []
    for x0, y0 in [((1, 2), (1, 0))] + (
        {3: [], 4: [((1, 1), (0, 1))], 6: [((2, 3), (0, 1))]}[g]
    ):
        x, y = x0, y0
        block = np.zeros((len(rows), keep), dtype=np.int64)
        # Reflected terms have identical coefficients on the invariant rows.
        for _ in range(g):
            A = np.ones((len(rows), keep), dtype=np.int64)
            for i, n in enumerate(dims):
                f = transform(n, x, y)[weights[:, i]]
                A = A * f[:, coordinates[i]] % PRIME
            # Doubled odd species contribute the constant frame determinant.
            block = (block + A) % PRIME
            x, y = rotate(x), rotate(y)
        assert (x, y) == (x0, y0)
        blocks.append(block)
    A = np.vstack(blocks)
    rank = nmod_mat(A.tolist(), PRIME).rank()
    assert rank == A.shape[0], (word, g, r, Y, A.shape, rank)
    return rank


def run():
    assert fmpz(PRIME).is_prime()
    for g in (3, 4, 6):
        for r in (3, 5):
            Y = g * (r + 5) - int(g == 3)
            ranks = [
                test(g, w, r, Y)
                for w in (
                    "3- 2+ 23 13 13 12 12",
                    "3 2 23 1- 1+ 13 13 12 12",
                    "3- 23 23 1+ 13 12 12",
                )
            ]
            print(
                "Coxeter number, excitation, length, simultaneous full row ranks in coroot frames:",
                g,
                (r - 1) // 2,
                Y,
                ranks,
            )


if __name__ == "__main__":
    run()
