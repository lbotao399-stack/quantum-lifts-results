"""Two multipliers in the cone, Weyl bounds and actual products in the ordinary sign."""

from functools import lru_cache
from itertools import product
from pathlib import Path
import gzip
import json
import sys

from flint import nmod_mat, fmpz
from origin import BASE, words, missing, rotation
from counts import molien, diagonal_defect

sys.path.insert(0, str(BASE / "quantum_fortuity_20261224"))
import cartans  # noqa: E402
from shifts import ce_bound, character  # noqa: E402

HERE = Path(__file__).resolve().parent
EXPECTED = {9: 188, 18: 592, 19: 719}


def cone(d):
    # Old d3 and d2 powers at residual charge 8.
    a, b = d - 15, 22 - d
    assert a + b == 7
    h0 = []
    h1 = []
    for x, y, z in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)):
        for i, j, m, n in product(range(2), repeat=4):
            for strong, weak in product(range(a), range(b)):
                if (
                    i + j + x + z + strong + weak != 8
                    or m + n + y + z + strong + weak != 8
                ):
                    continue
                shift = 2 * (i + m + weak) + 3 * (j + n + strong) - x - y - z
                (h0 if x + y + z == 0 else h1).append(shift)
    assert not h0 and max(h1) == 20 + a - 2
    syzygy = max(max(character(1, 0, 0, i)) - (3, 1, 0)[i] for i in range(3))
    assert syzygy == 3
    top = syzygy + 3 * a + 2 * b
    incoming = (ce_bound(8 - a, 0, 0) + 3 * a, ce_bound(8 - b, 0, 0) + 2 * b)
    assert max(*incoming, max(h1), top) < d + 5
    print(
        "First count, powers, new side, overlap, incoming",
        d,
        a,
        b,
        max(h1),
        top,
        *incoming,
    )


def bounds():
    # D3 alone for (13,5,5).
    assert 2 * 5 + 6 - 1 == 15 and ce_bound(4, 0, 0) + 3 <= 15
    for d in (18, 19):
        cone(d)
        w = list(words(0, 3))
        assert all(d + 3 - len(t) >= len(t) - 2 for t in w)
        vals = [missing(t, d + 3) for t in w]
        assert all(rotation(t, d + 3) == v[:2] for t, v in zip(w, vals, strict=True))
        r, n, cols = map(sum, zip(*vals, strict=True))
        assert (len(w), r, n, cols) == (13, 0, 928, EXPECTED[d] + 914)
        u, v, c = [molien(d, g)[3] for g in range(3)]
        wall, loss, trace = [t[3] for t in diagonal_defect(d)]
        assert 2 * wall == u + v and (loss, trace) == (910, 4)
        assert u + 3 * v + 2 * c == 6 * cols
        print(
            "Degree, traces, rows, Weyl, losses, compatible",
            d,
            u,
            v,
            c,
            n,
            cols,
            loss,
            trace,
            cols - loss - trace,
        )


def product_test(cyclic):
    prime = 1000003 if cyclic else 1000033
    assert fmpz(prime).is_prime()
    data = json.loads(gzip.decompress((HERE / "ordinary.json.gz").read_bytes()))
    g = [cartans.scalar_input(*v, cyclic) for v in data.pop("inputs")]
    assert len(g) == 48 and set(map(int, data)) == set(EXPECTED)

    @lru_cache(256)
    def expand(seq):
        if not seq:
            return {0: 1}
        return cartans.mul(expand(seq[:-1]), g[seq[-1]][1])

    for d, r in EXPECTED.items():
        rows = data[str(d)]
        assert len(rows) == r
        cap = {9: 2000, 18: 4520, 19: 4900}[d]
        if cyclic:
            cap = {9: 382, 18: 1506, 19: 1633}[d]
        mat = nmod_mat(r, cap, prime)
        loc = {}
        for i, w in enumerate(rows):
            assert all(0 <= j < len(g) for j in w)
            b = 5 if d == 9 else 8
            assert tuple(map(sum, zip(*(g[j][0] for j in w), strict=True))) == (
                d,
                b,
                b,
                d + 3,
            )
            for z, k in expand(tuple(w if cyclic else reversed(w))).items():
                if cyclic and not cartans.keep(z):
                    continue
                mat[i, loc.setdefault(z, len(loc))] = k % prime
        assert mat.rank() == r
        print("Products", prime, d, len(rows), len(loc), r)
        del mat


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    bounds()
    for test in (True, False):
        product_test(test)
