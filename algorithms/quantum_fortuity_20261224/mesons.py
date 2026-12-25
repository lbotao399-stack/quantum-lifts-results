"""Degree-four relations on the symmetric 12 by 12 meson in SO(8) SQCD."""

from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, prod


def sector(letters):
    t = [0] * 6
    for i in letters:
        t[i // 2] += 1 - 2 * (i % 2)
    return tuple(t)


def canonical(w):
    return tuple(sorted(map(abs, w), reverse=True))


def orbit(w):
    return (
        2 ** (6 - w.count(0))
        * factorial(6)
        // prod(factorial(c) for c in Counter(w).values())
    )


def entry(i, j):
    return min(i, j) * 12 + max(i, j)


def system():
    # J pairs 2i with 2i+1 in this basis.
    mesons = list(combinations_with_replacement(range(12), 2))
    count = Counter()
    reps = {}
    for i, j in combinations(range(12), 2):
        row = [((entry(i, k), entry(j, k ^ 1)), 1 - 2 * (k % 2)) for k in range(12)]
        for a, b in combinations_with_replacement(mesons, 2):
            w = sector((i, j) + a + b)
            weight = canonical(w)
            count[weight] += 1
            if weight != w:
                continue
            c = Counter()
            x = entry(*a)
            y = entry(*b)
            for pair, sign in row:
                c[tuple(sorted(pair + (x, y)))] += sign
            reps.setdefault(w, []).append({k: v for k, v in c.items() if v})
    assert sum(count.values()) == comb(12, 2) * comb(79, 2)
    assert all(len(columns) * orbit(w) == count[w] for w, columns in reps.items())
    return reps


def rank(columns, p, reverse):
    piv = {}
    for col in reversed(columns) if reverse else columns:
        row = col.copy()
        while row:
            k = (max if reverse else min)(row)
            if k not in piv:
                scale = pow(row[k], -1, p)
                piv[k] = {w: n * scale % p for w, n in row.items()}
                break
            v = row[k]
            for t, z in piv[k].items():
                value = (row.get(t, 0) - v * z) % p
                if value:
                    row[t] = value
                else:
                    row.pop(t, None)
    return len(piv)


def main():
    total = 0
    blocks = system()
    assert len(blocks) == 18
    assert sum(len(v) * orbit(w) for w, v in blocks.items()) == 203346
    for w, columns in sorted(blocks.items()):
        a = rank(columns, 1000003, False)
        b = rank(columns, 1000033, True)
        assert a == b
        print(
            "weight",
            w,
            "orbit",
            orbit(w),
            "columns",
            len(columns),
            "rank",
            a,
            flush=True,
        )
        total += a * orbit(w)
    assert comb(81, 4) == 1663740 and total == 196209
    assert comb(81, 4) - total == 1467531
    print(
        "degree four",
        comb(81, 4),
        "rank at least",
        total,
        "remaining at most",
        comb(81, 4) - total,
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    main()
