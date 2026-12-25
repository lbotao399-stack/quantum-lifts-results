"""Endpoint characters, compact multiplicities and the root-current coefficient."""

from collections import Counter, defaultdict
from functools import cache
from itertools import permutations
from math import prod
from pathlib import Path
import json


def sign(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])


@cache
def spin(n):
    return Counter(i - j for i in range(n + 1) for j in range(n - i + 1))


@cache
def tensor(u):
    a = {0: 1}
    for n in u:
        b = Counter()
        for m, h in spin(n).items():
            for k, d in a.items():
                b[m + k] += h * d
        a = b
    return (a.get(0, 0) - a.get(1, 0), a.get(1, 0) - a.get(2, 0))


def one_edge(t):
    # At degree d-1 allow one exterior pair and test all characters.
    # At degree d replace it by the full, unordered two-scalar path.
    a = b = c = e = 0
    for perm in permutations(range(3)):
        u = tuple(x + j - i for i, (x, j) in enumerate(zip(t, perm)))
        w = sign(perm)
        e += w * sum(tensor(u))
        for i in range(3):
            v = tuple(x - (j == i) for j, x in enumerate(u))
            c += w * sum(tensor(v))
            for j in range(i, 3):
                s, f = tensor(tuple(x - (slot == j) for slot, x in enumerate(v)))
                if i != j:
                    a += w * f
                b += w * s
    return a, a + b - c + e


def horizontal(t):
    # Two more polarized scalar slots, before restoring the two dots.
    m = tuple(v - 1 for v in t) + (0,)
    states = []
    for i in range(4):
        r = tuple(x + 2 * (j == i) for j, x in enumerate(m))
        if r == tuple(sorted(r, reverse=True)):
            states.append(r)
    assert sum(r[3] > 0 for r in states) == 1
    return states


def cayley(t):
    # Evaluate the 3x3 determinant differential at the identity. Change
    # the right column frame to the ordinary complex orthogonal model.
    # Each row of the perturbation occurs once at most.
    rows = range(3)

    def times(A, B):
        p = Counter()
        for i, h in A.items():
            for j, k in B.items():
                if not i & j:
                    p[i | j] += k * h
        return p

    def minor(R, k):
        p = Counter()
        for u in permutations(range(k)):
            a = {0: sign(u)}
            for i, j in enumerate(u):
                a = times(a, R[i][j])
            p.update(a)
        return p

    total = 0
    for w in permutations(rows):
        R = [[{0: int(i == j), 1 << i: int(w[i] == j)} for j in rows] for i in rows]
        G = [
            [sum((times(R[i][k], R[j][k]) for k in rows), Counter()) for j in rows]
            for i in rows
        ]
        a = {0: 1}
        for A, n in (
            (minor(G, 1), (t[0] - t[1]) // 2),
            (minor(G, 2), (t[1] - t[2]) // 2),
            (minor(R, 3), t[2]),
        ):
            for _ in range(n):
                a = times(a, A)
        total += sign(w) * a[7]
    assert total == prod(x + 2 - i for i, x in enumerate(t))
    return total


def radial(t, N, table, identities):
    d = sum(t)
    # Spin order 0,1,2. The variable s is the number of pairs of dots.
    n = [list(table[s]) for s in range(t[-1] + 1)]
    if N == d - 2:
        n[1][0] -= identities
    if N < d:
        n[0][1] += 1
    assert all(min(r) >= 0 for r in n)
    dims = list(map(sum, zip(*n)))
    rank = int(N == d - 2)
    return {
        "N": N,
        "multiplicities": n,
        "total": dims,
        "survivors": [v - rank * int(i < 2) for i, v in enumerate(dims)],
        "rank": rank,
    }


def main():
    data = defaultdict(dict)
    for row in Path("counts.txt").read_text().splitlines():
        a, b, c, s, *r = map(int, row.split())
        assert len(r) == 3
        data[a, b, c][s] = r
    assert list(data) == [
        (3, 3, 3),
        (7, 3, 3),
        (5, 5, 3),
        (33, 7, 3),
        (31, 9, 5),
        (29, 11, 7),
    ]
    checks = 0
    for c in range(3, 16, 2):
        for b in range(c, 25, 2):
            for a in range(b, 48 - b - c, 2):
                t = a, b, c
                k = len(set(t))
                assert one_edge(t) == (k, k + 1)
                assert len(horizontal(t)) == k + 1
                checks += 1
    print("odd triples through 47", checks)
    results = []
    for t, table in data.items():
        a, b, c = t
        d = sum(t)
        n1, n0 = one_edge(t)
        levels = horizontal(t)
        assert n0 - n1 == 1
        out = {
            "partition": t,
            "identities": [n1, n0],
            "terminal": levels,
            "physical": [],
        }
        contact = cayley(t)
        for N in (d - 2, d - 1, d):
            r = radial(t, N, table, len(levels) - 1)
            if N < d:
                # Exactly one mixed mark of scalar weight two.
                r["multiplier"] = (N - ((d - 3) + 1) - 1) * contact
                assert bool(r["multiplier"]) == bool(r["rank"])
            print(t, N, n1, n0, r["total"], r["rank"], r.get("multiplier"))
            out["physical"].append(r)
        results.append(out)
    control = results[0]["physical"][0]["multiplicities"]
    assert control == [[0, 1, 0], [2, 0, 5], [0, 2, 0], [1, 0, 0]]
    for i, k in ((1, 22), (2, 11)):
        assert results[i]["physical"][0]["multiplicities"][0] == [0, k + 1, 0]
    import sys

    report = json.dumps(results, indent=2) + "\n"
    if sys.argv[1:] == ["--record"]:
        Path("data.json").write_text(report)
    assert report == Path("data.json").read_text()


if __name__ == "__main__":
    main()
