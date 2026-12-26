"""Check the row on every candidate before imposing all highest or shift equations."""

from collections import defaultdict
from functools import cache
from heapq import heapify, heappop, heappush
from itertools import combinations_with_replacement
from certificate import P, TARGET, pair, read
from section import eq, diff


def profiles(m):
    # There is exactly one mixed path. The missing singletons are even.
    extra = sum(TARGET) - m
    for n in range(1, extra + 2):
        for mixed in (False, True):
            if not mixed and not n % 2:
                continue

            def even(left, start):
                if not left:
                    yield ()
                for j in range(start, left + 1):
                    for rest in even(left - j, j):
                        yield (("A", j + 1, bool((j + 1) % 2)),) + rest

            for a in even(extra + 1 - n, 1):
                if len(a) < m:
                    yield a + (("B", n, mixed),)


@cache
def slots(n):
    return [
        (u, tuple(u.count(i) for i in range(4)))
        for u in combinations_with_replacement(range(4), n)
    ]


def monomials(profile):
    def step(j, left, spins, w):
        if j == len(profile):
            if left[3] == 0 and len({(left[i] - spins[i]) % 2 for i in range(3)}) == 1:
                yield w
            return
        h, n, vector = profile[j]
        for u, t in slots(n):
            r = tuple(x - y for x, y in zip(left, t))
            if min(r) < 0 or r[3] > sum(k for _, k, _ in profile[j + 1 :]):
                continue
            for i in range(3) if vector else (-1,):
                f = h, i, u
                if j and profile[j - 1] == profile[j] and w[-1] > f:
                    continue
                yield from step(
                    j + 1, r, tuple(x + (q == i) for q, x in enumerate(spins)), w + (f,)
                )

    yield from step(0, TARGET, (0, 0, 0), ())


def annihilates(matrix, row, n):
    # Sparse row reduction on the two necessary section equations. Eliminate
    # the tested row with the same pivots, extending no assumption to a lift.
    rows = list(matrix.values())
    incidence = [set() for _ in range(n)]
    todo = []
    for i, v in enumerate(rows):
        todo.append((len(v), i))
        for k in v:
            incidence[k].add(i)
    heapify(todo)
    rank = 0
    while todo:
        size, i = heappop(todo)
        v = rows[i]
        if len(v) != size:
            continue
        j = min(v, key=lambda k: (len(incidence[k]), k))
        rank += 1
        for k in v:
            incidence[k].remove(i)
        rows[i] = {}
        inverse = pow(v.pop(j), -1, P)
        r = {k: (x * inverse) % P for k, x in v.items()}
        if j in row:
            c = row.pop(j)
            for k, x in r.items():
                a = (row.get(k, 0) - c * x) % P
                if a:
                    row[k] = a
                else:
                    row.pop(k, None)
        for other in incidence[j]:
            w = rows[other]
            c = w.pop(j)
            for k, x in r.items():
                a = (w.get(k, 0) - c * x) % P
                if a:
                    if k not in w:
                        incidence[k].add(other)
                    w[k] = a
                else:
                    del w[k]
                    incidence[k].remove(other)
            if w:
                heappush(todo, (len(w), other))
        incidence[j].clear()
    assert not row
    return n - rank


def check(row):
    total = 0
    for m, op in ((11, "d"), (12, "u")):
        size = raw = free = 0
        for profile in profiles(m):
            matrix = defaultdict(dict)
            y = {}
            n = 0
            for j, w in enumerate(monomials(profile)):
                n += 1
                v = {w: 1}
                for i in (1, 2):
                    for f, c in eq(v, TARGET, i).items():
                        if c % P:
                            matrix[i, f][j] = c % P
                c = pair(row, diff(v, TARGET, op))
                if c:
                    y[j] = c
            free += annihilates(matrix, y, n)
            raw += n
            size += 1
        total += raw
        print(
            "paths",
            m,
            "profiles",
            size,
            "raw",
            raw,
            "after two roots",
            free,
            "residual",
            0,
            flush=True,
        )
        assert free == {11: 31210, 12: 11784}[m]
    assert total == 499388


if __name__ == "__main__":
    check(read()[2])
