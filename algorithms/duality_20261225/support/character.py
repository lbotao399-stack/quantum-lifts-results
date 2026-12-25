"""Cartan monomials and hook products by the number of occupied planes."""

from functools import cache
from itertools import combinations, product
from math import comb
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "window"))
from charges import ALG, shifts  # noqa: E402


def local(w, e, hooks):
    length = sum(w) - e
    if length < 2 or length % 2:
        return 0
    n = sum(x > 0 for x in w)
    if not e:
        return 1
    if hooks:
        return comb(n - 1, e)
    if e == 1:
        return comb(n, 2)
    assert e == 2
    return comb(n, 3) + sum(
        all(w[i] >= j.count(i) + k.count(i) for i in j + k)
        for j, k in combinations(combinations(range(len(w)), 2), 2)
    )


@cache
def count(w, e, hooks=True):
    """Logarithmic derivative with total slot degree. Track factor number."""
    d = sum(w)
    if d == 0:
        return () if e else (1,)
    if (d - e) % 2:
        return ()
    a = [0] * ((d - e) // 2 + 1)
    for u in product(*(range(b + 1) for b in w)):
        if not sum(u):
            continue
        for x in range(e + 1):
            m = local(u, x, hooks)
            if not m:
                continue
            rest = w
            for j in range(1, max(w) + 1):
                if j * x > e:
                    break
                rest = tuple(b - c for b, c in zip(rest, u, strict=True))
                if min(rest) < 0:
                    break
                z = m * sum(u) * (-1) ** ((j - 1) * x)
                for i, v in enumerate(
                    count(tuple(sorted(rest, reverse=True)), e - j * x, hooks)
                ):
                    a[i + j] += z * v
    assert not any(i % d for i in a)
    return tuple(v // d for v in a)


def multiplicities(t, e, hooks):
    q = [0] * ((sum(t) - e) // 2 + 1)
    for w, k in shifts(t):
        for i, n in enumerate(count(w, e, hooks)):
            q[i] += n * k
    assert min(q) >= 0
    return q


@cache
def kostka(t, b):
    # Ordinary horizontal strips for the four polarized labels.
    if not b:
        return int(not t)
    return sum(
        kostka(tuple(i for i in u if i), b[:-1])
        for u in product(*(range(x, y + 1) for x, y in zip(t[1:] + (0,), t)))
        if sum(t) - sum(u) == b[-1]
    )


@cache
def table(r):
    src = ALG / ("so7_sp3_window_20261221" if r == 3 else "so9_sp4_window_20261221")
    tab = {}
    for line in (src / "data/cartan.txt").read_text().splitlines():
        label, y, a, h = line.split()
        t = tuple(ord(z) - 64 for z in label)
        assert (t, int(y)) not in tab
        tab[t, int(y)] = int(a), int(h)
    return tab


@cache
def allowed(b, y):
    """An upper bound for products on three occupied planes modulo three hooks."""
    assert len(b) == 4 and min(b) <= 2 and sum(b) <= 12 and y in (8, 10)
    all_count = marked = 0
    for (t, k), (a, h) in table(3).items():
        if k != y or sum(t) != sum(b) or len(t) > 4:
            continue
        m = kostka(t, b)
        all_count += a * m
        marked += h * m
    shape = tuple(sorted(b, reverse=True))
    assert all_count == sum(count(shape, sum(b) - y, False)[:4]), (b, y, all_count)
    low = sum(count(shape, sum(b) - y, True)[:4])
    return marked - low


def profile(r):
    t = 2 * r - 2, 3, 3, 2
    raw = sum(multiplicities(t, 2, False)[: r + 1])
    q = multiplicities(t, 2, True)
    low = sum(q[: r + 1])
    high = sum(q[r + 1 :])
    if r < 5:
        total = table(r)[t, 2 * r + 4]
        assert total[0] == raw
        marked = total[1]
    else:
        marked = sum(q) - 13
        if r <= 9:
            import csv

            with (HERE.parent / "window/lengths.csv").open() as stream:
                (row,) = (
                    row
                    for row in csv.DictReader(stream)
                    if int(row["rank"]) == r
                    and row["diagram"] == chr(62 + 2 * r) + "CCB"
                    and int(row["excess"]) == 2
                )
                assert int(row["C_loss"]) == 13
                assert int(row["B_loss"]) + int(row["B_in"]) == 13
    return raw, low, high, marked, marked - low


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print("rank raw low high marked excess_over_low")
    for r in range(3, 12):
        line = profile(r)
        print(r, *line)
        assert line[-1] == {3: 6, 4: 39, 5: 66}.get(r, 71)
