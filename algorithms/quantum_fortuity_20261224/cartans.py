"""Selected SU(3) trace products at the two-loop threshold. Verify from the words."""

from collections import Counter
from functools import cache, lru_cache
import gzip
from itertools import product
import json
from pathlib import Path
from flint import nmod_mat

HERE = Path(__file__).resolve().parent
TARGETS = {20: 847, 21: 972, 22: 1099, 23: 1227, 24: 1352}


def translate(words, flag):
    # The odd translation appends a slot on the right.
    out = Counter()
    for word, coefficient in words.items():
        prev = 0
        for j, x in enumerate(word):
            if not x & flag:
                v = word[:j] + (x | flag,) + word[j + 1 :]
                out[v] += coefficient * (-1) ** (prev + (x // flag).bit_count())
            prev += x.bit_count() - 1
    return out


def order(index):
    # Two coordinates for each species. The first six bits form an exterior
    # monomial, followed by eight six-bit unsigned exponents. The total
    # length in these tests never exceeds 27.
    if index < 6:
        return 1 << index
    return 1 << (6 + 6 * (index - 6))


@cache
def sign(x, y):
    return (-1) ** sum((x >> (i + 1)).bit_count() for i in range(6) if (y >> i) & 1)


def scalar_input(word, flags, cyclic):
    assert len(word) in (2, 3) and all(t in (1, 2, 4) for t in word)
    assert len(flags) == 3 and set(flags) <= {0, 1}
    counts = tuple(word.count(1 << j) + flag for j, flag in enumerate(flags)) + (
        len(word),
    )
    words = {tuple(word): 1}
    for j, flag in enumerate(flags):
        if flag:
            words = translate(words, 1 << j)
    out = Counter()
    for w, c in words.items():
        assert tuple(sum((x >> i) & 1 for x in w) for i in range(3)) == counts[:3]
        for side in product((0, 1), repeat=len(w)):
            i = sum(side)
            if cyclic:
                # Entries x+y, omega*x+omega^2*y, omega^2*x+omega*y.
                f = 3 * int((2 * i - len(w)) % 3 == 0)
            else:
                # Entries t+a, t-a, -2t.
                f = 1 + (-1) ** i + (-2) ** len(w) * int(i == 0)
            z = 0
            for x, v in zip(w, side, strict=True):
                bit = order(2 * (3, 5, 6, 1, 2, 4, 7).index(x) + v)
                if z & bit & 63:
                    break
                f *= sign(z & 63, bit & 63)
                z += bit
            else:
                out[z] += c * f
    return counts, {z: k for z, k in out.items() if k}


def mul(one, two):
    out = Counter()
    for x, c in one.items():
        for y, q in two.items():
            if not x & y & 63:
                out[x + y] += sign(x & 63, y & 63) * c * q
    return {k: v for k, v in out.items() if v}


@cache
def keep(z):
    # Retaining only one representative gives a lower bound on rank.
    other = ((z & 21) << 1) | ((z & 42) >> 1)
    for i in range(8):
        other |= ((z >> (6 + 6 * i)) & 63) << (6 + 6 * (i ^ 1))
    return z <= other


def check(cyclic):
    p = 1000003 if cyclic else 1000033
    with gzip.open(HERE / "products.json.gz") as f:
        data = json.load(f)
    entries = [scalar_input(word, flags, cyclic) for word, flags in data.pop("inputs")]
    assert len(entries) == 48 and all(col for q, col in entries)
    assert sorted(map(int, data)) == list(TARGETS)

    @lru_cache(256)
    def expand(seq):
        if not seq:
            return {0: 1}
        return mul(expand(seq[:-1]), entries[seq[-1]][1])

    for d, target in TARGETS.items():
        rows = data[str(d)]
        assert len(rows) == target
        columns = {}
        cap = target + 914 if cyclic else 5280 + (d - 20) * 380
        A = nmod_mat(target, cap, p)
        for i, r in enumerate(rows if cyclic else reversed(rows)):
            assert all(0 <= j < len(entries) for j in r)
            assert tuple(map(sum, zip(*(entries[j][0] for j in r), strict=True))) == (
                d,
                8,
                8,
                d + 3,
            )
            col = expand(tuple(r if cyclic else reversed(r)))
            for z, c in col.items():
                if cyclic and not keep(z):
                    continue
                A[i, columns.setdefault(z, len(columns))] = c % p
        rank = A.rank()
        print(
            "cyclic" if cyclic else "split",
            p,
            "first count",
            d,
            "rows",
            len(rows),
            "occupied columns",
            len(columns),
            "rank",
            rank,
            flush=True,
        )
        assert rank == target
        del A


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    check(True)
    check(False)
