"""Two more source degrees from the existing three-colour census."""

from collections import Counter
import csv
import gzip
from itertools import product
import json
from math import comb
from pathlib import Path
from flint import fmpz_mat


def census():
    data = Path(__file__).resolve().parents[1] / "su3_window_20261221/level36/data"
    expected = {(6, 9, 1): 0, (7, 10, -1): 1, (6, 10, 1): 193, (7, 11, -1): 242}
    with gzip.open(data / "su3-36.csv.gz", "rt") as f:
        for v in csv.DictReader(f):
            if tuple(
                int(v[x]) for x in ("n_plus", "n_minus", "theta_2", "theta_3")
            ) != (0, 0, 4, 4):
                continue
            key = tuple(int(v[x]) for x in ("theta_1", "length", "conjugation"))
            if key in expected:
                dim = (
                    int(v["finite_cochains"]) - int(v["incoming"]) - int(v["outgoing"])
                )
                assert dim == int(v["classical"]) == expected.pop(key)
    assert not expected
    dims = Counter()
    with gzip.open(data / "su3-36-cartan.jsonl.gz", "rt") as f:
        for rec in map(json.loads, f):
            t = rec["t"]
            h = sum(t) - 8
            if len(t) > 3 or h not in (6, 7) or rec["Y"] not in (h + 2, h + 4):
                continue
            x, y, z = (t + [0, 0])[:3]
            mult = sum(
                z <= h + 4 - i <= y and h + 4 - i <= h <= i for i in range(y, x + 1)
            )
            dims[h, rec["Y"]] += mult * rec["cartan"]
    assert dims == {(6, 8): 18, (7, 9): 41, (6, 10): 193, (7, 11): 242}
    print("Earlier Cartan dimensions (first count, length):", sorted(dims.items()))


def powers(n):
    return [(i, j, n - i - j) for i in range(n + 1) for j in range(n - i + 1)]


def monomials(n, d):
    return [
        x + y for x, y in product(powers(n), repeat=2) if x[0] - x[2] + y[2] - y[0] == d
    ]


def raise_colour(w, k):
    # e and e^2 on the defining and contragredient generators.
    c = Counter()
    for i in range(3 - k):
        for a, b, s in [(i + k, i, 1), (i + 3, i + k + 3, -1)]:
            if w[a]:
                t = list(w)
                t[a] -= 1
                t[b] += 1
                c[tuple(t)] += w[a] * s
    return c


def generators():
    results = []
    for n in (4, 5, 6):
        x = monomials(n, n - 1)
        y = monomials(n, n)
        z = monomials(n, n + 1)
        first = {w: raise_colour(w, 1) for w in x}
        second = {w: raise_colour(w, 2) for w in x}
        c = [[first[w][k] for k in y] + [second[w][k] for k in z] for w in x]
        p = {(i, n - i, 0, 0, i, n - i): comb(n, i) for i in range(n + 1)}
        for j in (1, 2):
            test = Counter()
            for k, v in p.items():
                test.update({w: v * a for w, a in raise_colour(k, j).items()})
            assert not any(test.values())
        before = fmpz_mat(c).rank()
        after = fmpz_mat(c + [[p.get(k, 0) for k in y] + [0] * len(z)]).rank()
        assert after == before + 1
        results.append((n, len(x), len(y) + len(z), before, after))
    assert results == [(4, 18, 22, 16, 17), (5, 28, 34, 25, 26), (6, 38, 50, 35, 36)]
    print("Centralizer tests (degree, domain, range, rank, augmented):", results)
    # Two copies of the nonzero linear form on the two Cartans. The
    # Koszul sign differs between the two arrows after the first split.
    a = fmpz_mat([[1, 1]])
    identity = fmpz_mat([[1, 0], [0, 1]])

    def tensor(A, B):
        return [
            [A[i, j] * B[k, t] for j in range(A.ncols()) for t in range(B.ncols())]
            for i in range(A.nrows())
            for k in range(B.nrows())
        ]

    first = fmpz_mat(tensor(a, identity) + tensor(identity, a))
    last = fmpz_mat([[1, 1, -1, -1]])
    assert last * first == fmpz_mat(1, 4)
    assert first.rank() + last.rank() == 4
    print(
        "Middle dimension, incoming and outgoing ranks:", 4, first.rank(), last.rank()
    )


def slots(B, h):
    # x2, x3, x23, f, x12, x13. Count before the linear split.
    weights = (2, 1, 1, 0, 0, -1, -1, -2)
    for x in range(h + 1):
        for y in range(h - x + 1):
            z = h - x - y
            for f in range(B + 1):
                i = B - x - z - f
                j = B - y - z - f
                if min(i, j) < 0 or max(i, j, z) > 8:
                    continue
                n = h + f + i + j
                w = 2 * (x + y + f) + sum(sum(weights[:u]) for u in (z, i, j))
                yield n - h + w // 2 - 1, (x, y, z, f, i, j, n, w)


def bounds():
    old = [(d, v) for d, v in slots(4, 1) if d >= 11]
    assert sorted(old) == [
        (11, (0, 1, 0, 0, 4, 3, 8, 10)),
        (11, (1, 0, 0, 0, 3, 4, 8, 10)),
    ]
    print("Only possible old middle terms:", old)
    for B in range(6, 31):
        assert max(d for d, v in slots(B, 0)) <= 3 * B - 2
        assert (5 * B + 5) // 2 - 1 <= 3 * B - 2
        assert 2 * B + 4 <= 3 * B - 2
        assert 3 * (B - 4) + 5 < 3 * B - 1
        # Linear split of the cone leaves at most B-5 high f factors.
        for d in range(3):
            top = -100
            for iz, jz in product(range(2), repeat=2):
                h = d - iz - jz
                if h < 0:
                    continue
                for _, (x, y, z, f, i, j, n, w) in slots(B, h):
                    if i > 2 or j > 2:
                        continue
                    value = (
                        3 * (i + j)
                        - (i == 2)
                        - (j == 2)
                        + 2 * f
                        + min(f, B - 5)
                        - h
                        - iz
                        - 2 * jz
                    )
                    top = max(top, value)
            assert top <= (3 * B + 1, 3 * B, 3 * B - 2)[d]
    print("Cubic cone degree checks passed.")


def run():
    census()
    generators()
    bounds()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    run()
