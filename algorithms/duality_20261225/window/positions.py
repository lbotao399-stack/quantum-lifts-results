"""Charge positions and component counts in the same band, using two different sums."""

from collections import Counter, defaultdict
from csv import DictReader
from itertools import permutations
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load():
    tables = defaultdict(dict)
    for final, name in enumerate(["lower", "spins"]):
        with (HERE / (name + ".csv")).open(newline="") as f:
            for row in DictReader(f):
                r = int(row["rank"])
                if final and row["kind"] != "compact":
                    continue
                j = 4 * r + 14 if final else int(row["level"])
                scale = 2 if final else 1
                keys = (
                    ["first", "second", "third", "JR"]
                    if final
                    else ["2a", "2b", "2c", "2JR"]
                )
                t = tuple(scale * int(row[k]) for k in keys)
                assert sum(t[:3]) == j
                key = t + (int(row["excess"]),)
                terms = tuple(
                    int(row[n])
                    for n in [
                        "universal",
                        "B_classical",
                        "B_in",
                        "B_out",
                        "C_classical_and_survivors",
                        "C_simple",
                        "outside_products",
                    ]
                )
                assert (
                    terms[1] - terms[4] == terms[2] + terms[3]
                    and terms[4] >= terms[5] + terms[6]
                )
                assert key not in tables[r, j]
                if any(terms):
                    tables[r, j][key] = terms
    return tables


def positions(j, table):
    # Count a charge only if ALL possible compact contributors were tested.
    # Distinguish permutations of the three flavours and both right weights.
    seen = Counter()
    entries = set()
    for (a, b, c, k, e), (u, h, i, o, end, simple, rest) in table.items():
        if not (i or o or simple or rest):
            continue
        for v in range(c, b + 1, 2):
            for w in range(b, a + 1, 2):
                z = j - v - w
                for x in range(v, w + 1, 2):
                    y = v + w - x
                    if x < y or y < z or y + z > 16:
                        continue
                    for q in range(k % 2, k + 1, 2):
                        assert z >= q
                        for triple in set(permutations((x, y, z))):
                            for signed in {q, -q}:
                                key = triple + (signed, e)
                                entries.add(key)
                                for tag, n in enumerate((i + o, simple, rest)):
                                    if n:
                                        seen[key, tag] += n
    return tuple(sum(seen[key, t] > 0 for key in entries) for t in range(3)) + tuple(
        sum(seen[key, t] for key in entries) for t in range(3)
    )


def components(table):
    q = Counter()
    for (a, b, c, k, e), (u, h, i, o, end, simple, rest) in table.items():
        dim = prod([(a - b) // 2 + 1, (a - c) // 2 + 2, (b - c) // 2 + 1, k + 1]) // 2
        for tag, n in enumerate((u - end, i, o, simple, rest)):
            q[tag] += dim * n
    assert q[1] == q[2]
    return [q[i] for i in [0, 1, 3, 4]]


def main():
    data = load()
    print(
        "rank | changing positions: states, products, quotient | components in these positions | all selected compact components: deficit, pairs, gains, quotient"
    )
    for r in range(3, 10):
        a = Counter()
        b = Counter()
        for j in range(4 * r + 4, 4 * r + 15):
            t = data[r, j]
            assert t
            a.update(dict(enumerate(positions(j, t))))
            b.update(dict(enumerate(components(t))))
        x = [a[i] for i in range(6)]
        v = [b[i] for i in range(4)]
        assert v[2:] == [25 * (r - 1) * (2 * r - 1), (r - 2) * (2 * r - 3)]
        assert v[1] == {3: 1040, 4: 10031, 5: 30069, 6: 55649}.get(
            r, 3374 * r * r - 12923 * r + 11828
        )
        if r == 9:
            assert v[0] == 185672 * r * r - 462768 * r + 219404
        print(r, "|", *x[:3], "|", *x[3:], "|", *v)
        assert x[3] % 2 == 0
        if r == 8:
            ref = x
        if r == 9:
            assert x == ref


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
