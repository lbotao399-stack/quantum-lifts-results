"""Both signs of the SU(3) source and scalar multiplication on the quotient."""

from collections import Counter
from functools import cache
from pathlib import Path
import sys

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
for folder in ("su3_collision_20261224", "su3_lower_20261224", "su3_residue_20261224"):
    sys.path.insert(0, str(HERE.parent / folder))

from counts import diagonal_defect, molien, odd_basis, series  # noqa: E402
from walls import missing, words  # noqa: E402
from source import top  # noqa: E402
from shifts import ce_bound  # noqa: E402


def even(d):
    return (21200 + 760 * (d - 34) + 2 * (-1, 3, -2)[(d - 10) % 3]) // 6 - 914


def compare():
    assert top(8, True)[1][0] == 24 and ce_bound(4, 0, 0) + 3 * 4 <= 23
    assert 24 - 5 < 20
    print("cubic cone, column one upper shift 24, last possible error 19")
    for d in (20, 21):
        v = [missing(w, d + 3, recheck=True) for w in words(0, 3)]
        ranks = tuple(map(sum, zip(*v, strict=True)))
        assert len(v) == 13 and ranks == (0, 928, even(d) + 914)
        print("compatibility", d, "lists", len(v), "deficit rows columns", *ranks)
    for d in range(20, 26):
        i, r, c = [molien(d, j)[3] for j in range(3)]
        z, small, trace = diagonal_defect(d)
        assert (i, r, c) == (21200 + 760 * (d - 34), 0, (-1, 3, -2)[(d - 10) % 3])
        assert i + r == 2 * z[3] and (small[3], trace[3]) == (910, 4)
        assert (i + 3 * r + 2 * c) // 6 - small[3] - trace[3] == even(d)
        n = even(d)
        print(
            "first count",
            d,
            "trace",
            i,
            r,
            c,
            "stable",
            n,
            "source",
            n + 125,
            n + 91,
            n + 90,
        )
    for d in range(25, 100):
        assert even(d) == even(d - 2) + even(d - 3) - even(d - 5)
    assert 9 * 1981808640 == 17836277760
    for k in range(10, 25):
        g = sum(1 + i for i in range(0, k + 3, 2))
        assert g == (1 + (k + 2) // 2) ** 2
    print(
        "level 72 second pairing",
        9 * 1981808640,
        "even images",
        sum(1 + i for i in range(0, 13, 2)),
    )


@cache
def projected(k):
    rows = list(odd_basis(k))
    assert len(rows) == len(set(rows)) == 125
    assert Counter((m, sum(w)) for m, w, tr, c in rows) == {
        (m, r): n for (h, m, r), n in series().items() if h == 3
    }
    first = [a for a in rows if a[0] > 0 and sum(a[1]) < 2]
    second = [a for a in rows if a[0] > 0 and sum(a[1]) >= 2]
    assert len(first) == 34 and second == [
        (1, (2, 0, 0), (0, 0, 0), (k, 0, 0, 0, 0, 0, 0))
    ]
    alive = [(w, tr, c) for m, w, tr, c in rows if not m]
    assert len(alive) == 90
    spare = Counter()
    for w, tr, (t, x, y, h, i, j, f) in alive:
        spare[t - i - j - 2 * h - 2 * f - w[0] - 2 * w[1] - 2 * w[2] - k + 10] += 1
    assert spare == {3: 7, 4: 23, 5: 24, 6: 19, 7: 17}
    return alive


def action(k, degree):
    source = projected(k)
    target = projected(k + degree)
    v = fmpz_mat(len(target), len(source))
    for i, (w, tr, c) in enumerate(source):
        # p=3t^2+s and q=-2t^3+2ts. The simple quadratic s acts by
        # removing both translations 2,3 and inserting one first graviton.
        j = target.index((w, tr, (c[0] + degree,) + c[1:]))
        v[j, i] = 3 if degree == 2 else -2
        if tr[1:] == (1, 1):
            j = target.index(
                ((w[0] + 1,) + w[1:], (tr[0], 0, 0), (c[0] + degree - 2,) + c[1:])
            )
            v[j, i] = 1 if degree == 2 else 2
    return v


def delta(k):
    p = action(k, 2)
    q = action(k, 3)
    assert p.rank() == q.rank() == 90
    assert action(k + 2, 3) * p == action(k + 3, 2) * q
    v = 4 * action(k + 4, 2) * action(k + 2, 2) * p - 27 * action(k + 3, 3) * q
    assert v.rank() == 22
    values = Counter(int(x) for x in v.entries())
    assert values == {0: 8078, 324: 22}
    return v


def wall():
    table = Counter(tr for w, tr, c in projected(10))
    assert table[0, 1, 1] == 7 and table[1, 1, 1] == 15
    print("simple translation sets", sorted(table.items()))
    for k in (10, 11, 19):
        assert ((0, 0, 0), (0, 1, 1), (k + 3, 0, 0, 0, 0, 0, 3)) in projected(k)
        assert ((1, 0, 0), (0, 0, 0), (k + 7, 0, 0, 0, 0, 0, 3)) in projected(k + 6)
        first = delta(k)
        second = delta(k + 6) * first
        assert second.is_zero()
        assert first == delta(k + 1)
        print(
            "k",
            k,
            "p q discriminant square ranks",
            90,
            90,
            first.rank(),
            second.rank(),
            "nonzero entries 22 of value 324",
        )
    print("scalar divisor, length two", 22, "length one", 90 - 2 * 22)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    compare()
    wall()
