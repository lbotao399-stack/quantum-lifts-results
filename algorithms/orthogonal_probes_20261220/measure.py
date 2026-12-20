"""Exact weak-limit charge blocks, expectations and the simultaneous finite test."""

from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import sys
import json


def expectation(x, y):
    return (F(3, 8) + x / 8, F(1, 32) + x / 32, 3 * x / 8 + y / 2)


def arow(p, k):
    # Mean n, and probability of two dots.
    return F(2 * k, 3 * p), F(k * (k - 1), 3 * p * (p + 1))


def trow(p, k):
    double = F(2 * (k - 1), 3 * p + k - 2)
    return 1 + double, double


def data():
    selection = defaultdict(list)
    for line in Path("selection.txt").read_text().splitlines():
        p, *item = map(int, line.split())
        selection[p].append(item)
    assert list(selection) == list(range(9, 26, 2))
    for rows in selection.values():
        assert [a[0] for a in rows] == [1, 2, 3]
    chosen = [
        p
        for p, rows in selection.items()
        if all(
            m >= 300000 and g > low and parent > 0 for k, m, g, low, parent, f in rows
        )
    ][:3]
    assert chosen == [13, 15, 17]
    branches = defaultdict(list)
    for line in Path("branches.txt").read_text().splitlines():
        p, k, s, size = map(int, line.split())
        assert s == len(branches[p, k]) and size >= 0 and (s % 2 == 0 or not size)
        branches[p, k].append(size)
    assert len(branches) == 9
    output = []
    widths = (F(1, 4), F(1, 16), F(5, 4))
    tails = F(0)
    for p in chosen:
        for k, m, g, low, parent, f in selection[p]:
            allstable = branches[p, k]
            assert len(allstable) == p and allstable[0] == m and f > 0
            h = g - low
            assert h > 0 and parent > 0 and h + parent < m
            shape = (p - int(k == 3), p - int(k >= 2), p - 1)
            a, b, c = shape
            copies = (a - b + 1) * (b - c + 1) * (a - c + 2) * (k + 1) // 2
            rrow = arow(p, k)
            translation = trow(p, k)
            # Additional flavour insertion, only for checking non-affinity.
            tail = (2, 1, 3)[k - 1]
            flavour = (F(k, 3 * p - 1 - shape[tail - 1] + tail), F(0))
            x, y = rrow
            u, v = translation
            det = (x - flavour[0]) * v - (u - flavour[0]) * y
            assert bool(det) == (k != 1)
            for X, Y in (rrow, translation, flavour):
                assert min(1 - X + Y, X - 2 * Y, Y) >= 0
            lower, upper = expectation(*rrow), expectation(*translation)
            diff = tuple((b - a) / w for a, b, w in zip(lower, upper, widths))
            assert diff[0] == diff[1] and min(diff) > F(1, 5)
            rows = []
            for excess in (1, 0):
                N = 3 * p + 1 - 2 * excess
                pop = [m + excess, *allstable[1:]]
                count = h + excess
                fraction = F(count, pop[0])
                # Uniform finite error, allowing arbitrary correlations between probes.
                bound = F(50, pop[0] + 2)
                tails += 3 * bound
                rows.append(
                    dict(
                        N=N,
                        multiplicities=pop,
                        full=sum(pop) * copies,
                        rectangle=count,
                        parent=parent,
                        conditional_error_bound=bound,
                        weighted=[w * fraction for w in diff],
                    )
                )
            drop = [u - v for u, v in zip(rows[0]["weighted"], rows[1]["weighted"])]
            assert drop == [w * (m - h) / (m * (m + 1)) for w in diff] and min(drop) > 0
            print(
                "p,k",
                p,
                k,
                "m,h,t",
                m + 1,
                h + 1,
                parent,
                "contrasts",
                *diff,
                "drop",
                *drop,
            )
            output.append(
                dict(
                    p=p,
                    k=k,
                    j=6 * p + k,
                    shape=shape,
                    compact_dimension=copies,
                    physical=rows,
                    rectangular=lower,
                    translated=upper,
                    flavour=expectation(*flavour),
                    independence_minor=det,
                    contrasts=diff,
                    drop=drop,
                )
            )
    assert tails <= F(54 * 50, 300002) < F(1, 100)
    print("54 tests", tails, "less than", F(54 * 50, 300002))
    return dict(chosen=chosen, family_error_bound=tails, tests=output)


if __name__ == "__main__":
    out = json.dumps(data(), indent=2, default=str) + "\n"
    if sys.argv[1:] == ["--record"]:
        Path("data.json").write_text(out)
    assert Path("data.json").read_text() == out
