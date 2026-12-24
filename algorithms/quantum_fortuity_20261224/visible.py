"""Exact Cartan restriction of the first SU(3) seven-letter class."""

from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
import sys
import gzip
import csv
import json
from fractions import Fraction
from functools import lru_cache
from math import prod
from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/su3_primary_20261220"))
import parent as p  # noqa: E402


@cache
def sign(w):
    odd = [x for x in w if x % 2 == 0]
    if len(odd) > len(set(odd)):
        return 0
    return (-1) ** sum(t > u for pos, t in enumerate(odd) for u in odd[pos + 1 :])


def clean(c):
    return {v: k for v, k in c.items() if k}


@cache
def tr(w, mode):
    # mode 0 has the Cartan coordinates (t+a,t-a,-2t).
    # mode 1 has independent entries in the first two colours.
    out = Counter()
    for slots in product((0, 1), repeat=len(w)):
        if mode == 0:
            k = 1 + (-1) ** sum(slots) + (-2) ** len(w) * (not sum(slots))
        else:
            k = (-1) ** len(w) + (len(set(slots)) == 1)
        if not k:
            continue
        v = tuple(i + 2 * j for i, j in zip(w, slots, strict=True))
        out[tuple(sorted(v))] += k * sign(v)
    return clean(out)


def multiply(a, b):
    out = Counter()
    for u, c in a.items():
        for v, k in b.items():
            out[tuple(sorted(u + v))] += sign(u + v) * c * k
    return clean(out)


def restrict(row, mode):
    out = Counter()
    for word, c in row.items():
        term = {(): c}
        for w in word:
            assert all((x % 8) <= 1 for x in w)
            term = multiply(term, tr(w, mode))
        out.update(term)
    return clean(out)


def shift(a, slot):
    out = Counter()
    for w, c in a.items():
        for i, x in enumerate(w):
            if slot == 2 and x % 2:
                continue
            x0 = x // 8 * 8 + x % 2
            d = p.unpack(x0)
            assert d[slot] < 4
            y = x + (40, 8, 1)[slot]
            f = d[slot] + 1
            v = w[:i] + (y,) + w[i + 1 :]
            out[tuple(sorted(v))] += c * f * sign(v)
            if slot == 2:
                c *= (-1) ** (1 - x % 2)
    return clean(out)


def singles(n, mode):
    out = []
    for i, j in product((0, 1), repeat=2):
        if n < i + j:
            continue
        w = bytes([1] * (n - i - j) + [40] * i + [8] * j)
        for k in (0, 1):
            scalars = n - i - j + k
            if scalars > 2:
                continue
            v = tr(w, mode)
            if k:
                v = shift(v, 2)
            if not v:
                continue
            for a in range(i, 5):
                z = v
                for b in range(j, 5):
                    out.append(((a, b, scalars), z))
                    if b < 4:
                        z = shift(z, 1)
                if a < 4:
                    v = shift(v, 0)
    return out


def columns(mode, charges=(4, 4, 2)):
    two = singles(2, mode)
    three = {}
    for deg, col in singles(3, mode):
        three.setdefault(deg, []).append(col)
    out = []
    for i, (s, v) in enumerate(two):
        for t, w in two[i:]:
            z = tuple(x - a - b for x, a, b in zip(charges, s, t, strict=True))
            if z not in three:
                continue
            for item in three[z]:
                q = multiply(multiply(v, w), item)
                if q:
                    out.append(q)
    return out


def parity(i):
    return p.odd[i // 2]


def change(u, bit, dot):
    out = Counter()
    for w, c in u.items():
        for i, x in enumerate(w):
            k = x // 2
            y, z, m = p.unpack(k)
            if dot > 0 and not m & bit and (y, z)[dot - 1] or dot < 0 and m & bit:
                d = p.sign((m // (bit * 2)).bit_count()) * c
                if dot > 0:
                    j = k + bit - (40, 8)[dot - 1]
                else:
                    j = k - bit + (40, 8)[-dot - 1]
                    d *= (y, z)[-dot - 1] + 1
                z0 = w[:i] + (2 * j + x % 2,) + w[i + 1 :]
                a = [x for x in z0 if parity(x)]
                if len(set(a)) == len(a):
                    out[tuple(sorted(z0))] += d * (-1) ** sum(
                        t > r for h, t in enumerate(a) for r in a[h + 1 :]
                    )
            if parity(x):
                c = -c
    return clean(out)


def sorted_word(w):
    odd = [t for t in w if p.odd[t // 2]]
    if len(odd) != len(set(odd)):
        return 0, ()
    sgn = (-1) ** sum(x > y for i, x in enumerate(odd) for y in odd[i + 1 :])
    return sgn, tuple(sorted(w))


@lru_cache(4096)
def permutations(w):
    c = Counter()
    for k in product((0, 1), repeat=len(w)):
        if sum(k) % 2:
            continue
        v = tuple(2 * i + j for i, j in zip(w, k, strict=True))
        sign, key = sorted_word(v)
        if sign:
            c[key] += sign * (2 + (-2) ** len(w) * (not sum(k)))
    return clean(c)


def diagonal(row):
    out = Counter()
    for traces, c in row.items():
        combos = [permutations(t).items() for t in traces]
        for level in product(*combos):
            key = tuple(i for w, _ in level for i in w)
            s, r = sorted_word(key)
            if s:
                out[r] += s * c * prod(g for _, g in level)
    return clean(out)


def ranks(a, b):
    cols = a + [b]
    rows = sorted(set().union(*(t.keys() for t in cols)))
    mat = [[c.get(k, 0) for k in rows] for c in cols]
    pair = (fmpz_mat(mat[:-1]).rank(), fmpz_mat(mat).rank())
    assert pair == (28, 29)
    print("rows", len(rows), "columns", len(a), "input support", len(b), "ranks", *pair)


def charges():
    base = HERE.parent
    # Check all signs and dotted shifts of the projected module used below.
    kept = []
    with gzip.open(base / "su_quantum_20261221/su3-quotient.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            j, u, v, x, y, z, Y, sign, states, marked, outside = map(int, r.values())
            assert states == marked + outside and outside > 0 and j >= 24
            if j not in [24, 28, 30, 32] or u != v:
                continue
            k = (j - 24) // 2
            if (x + u, y + u, z + u) != (4 + k, 4, 4):
                continue
            if Y - x == 5:
                kept.append((j, u, Y, sign, outside))
            if Y - x == 3 and j == 32:
                assert (u, sign, outside) in [(0, 1, 1), (1, -1, 2)]
    assert kept == [(24, 2, 7, -1, 1), (28, 4, 7, -1, 1)]
    print("outside at j=24,28,30,32 with h=5", kept)
    census = base / "su3_window_20261221/level36/data"
    needles = {
        (24, 2, 2, 2, 2, 2, 7, -1): (59443, 28482, 28733, 2228, 2227, 2227),
        (28, 4, 4, 2, 0, 0, 7, -1): (3604, 2244, 1331, 29, 28, 28),
    }
    with gzip.open(census / "su3-36.csv.gz", "rt") as f:
        for r in csv.reader(f):
            if not r[0].isdecimal():
                continue
            location = tuple(map(int, r[:8]))
            if location in needles:
                got = tuple(map(int, r[8:14]))
                assert got == needles.pop(location), (location, got)
                print("native row", location, got)
    assert not needles
    shapes = {((4, 4, 4), 9): (1, 1), ((2,) * 5, 7): (1, 0)}
    with gzip.open(census / "su3-36.json.gz") as f:
        for item in json.load(f):
            t = tuple(item["t"])
            for i, count in enumerate(item["H"]):
                if (t, i) in shapes:
                    assert shapes.pop((t, i)) == (count, item["stable"][i])
    assert not shapes
    with gzip.open(census / "su3-36-cartan.jsonl.gz", "rt") as f:
        diag = {
            (tuple(el["t"]), el["Y"]): (el["C"], el["cartan"])
            for el in map(json.loads, f)
        }
    assert diag.get(((4, 4, 4), 9), (0, 0)) == (0, 0) and diag[((2,) * 5, 7)] == (1, 0)
    print("DDD and BBBBB Cartan cochain dimensions", 0, 1)


def main():
    charges()
    row = p.op(p.read(), 1, 0)
    assert (
        len(row) == 5893
        and p.digest(row)
        == "be8c04f47bfb6e8a84d8b9bdfe544add152a108a96e1973d97196e8dee16c5d2"
    )
    # The restricted one-flavour encoding is p.key plus twice the Cartan bit.
    X = (1, 3, 10, 18, 40, 50, 80)
    Y = (3, 3, 8, 16, 42, 48, 82)
    for mode in (0, 1):
        b = restrict(row, mode)
        a = columns(mode)
        assert len(a) == 67
        ranks(a, b)
        if mode == 0:
            assert all(col.get(X, 0) == col.get(Y, 0) for col in a)
            vals = [col[X] for col in a if col.get(X)]
            assert sorted(vals) == [-192, -96, 96, 192]
            print("four simultaneous nonzeros", vals)
            assert Fraction(b[X] - b[Y], p.tot) == Fraction(-2560, 9)

            # In the general encoding the letter key comes first and the
            # Cartan bit last. The order of odd letters is unchanged.
            def full(w):
                return tuple(sorted(2 * (i // 8 * 8 + i % 2) + (i % 8) // 2 for i in w))

            low = {full(k): c for k, c in b.items()}
            assert low == diagonal(row)
        sign.cache_clear()
        tr.cache_clear()
    # Route A substitutes on the restricted polynomial. Route B applies the
    # ordered substitutions on complete trace words and then restricts.
    for step in [(2, 1), (2, 2), (4, 1), (4, 2)]:
        low = change(low, *step)
        row = p.op(row, *step)
    assert (
        len(row) == 88204
        and p.digest(row)
        == "852602d8c43fd503a13e2cb27038e6eb75883fb885887b3d5c83751e81a798b6"
    )
    assert len(low) == 4444 and diagonal(row) == low
    print("terms before and after restriction", len(row), len(low))
    for step in [(4, -2), (4, -1), (2, -2), (2, -1)]:
        low = change(low, *step)
    x, y = [Fraction(low[full(w)], p.tot) for w in (X, Y)]
    assert (x, y, x - y) == (
        Fraction(-716800, 9),
        Fraction(-102400, 9),
        Fraction(-204800, 3),
    )
    print("ordered return, coefficients and difference", x, y, x - y)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    main()
