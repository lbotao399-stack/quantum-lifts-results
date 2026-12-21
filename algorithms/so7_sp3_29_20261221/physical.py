"""Complete adjacent charge spaces and first-map harmonic reductions at both ends."""

import sys
from collections import Counter, defaultdict
from products29 import output, pages
from itertools import permutations
from compare import (
    source,
    ROOT,
    SP,
    SO,
    diagram,
    code,
)


def compact_counts(magnetic):
    D = Counter()
    for (j, e, x, y, z, u, v), n in magnetic.items():
        if n:
            D[j, x + u, y + u, z + u, v, u] += n
    C = Counter()
    for j, x, y, z, v, u in D:
        if min(x - y, y - z, v) < 0:
            continue
        h = 0
        for p in permutations(range(3)):
            a, b, c = (l + 2 * (p[i] - i) for i, l in enumerate((x, y, z)))
            sign = (-1) ** sum(i > k for h0, i in enumerate(p) for k in p[h0 + 1 :])
            h += sign * (D[j, a, b, c, v, u] - D[j, a, b, c, v + 2, u])
        assert h >= 0
        if h:
            C[j, x, y, z, v, u] = h
    back = Counter()
    for (j, x, y, z, v, u), n in C.items():
        for i in range(y, x + 1, 2):
            for k in range(z, y + 1, 2):
                for a in range(k, i + 1, 2):
                    for b in range(-v, v + 1, 2):
                        back[j, a, i + k - a, x + y + z - i - k, b, u] += n
    assert D == back
    for label, T in [("magnetic", D), ("compact", C)]:
        numbers = [h * T[(*k[:-1], k[-1] - 1)] for k, h in T.items()]
        print(label, len(T), sum(n > 0 for n in numbers), sum(numbers))
    return C


def partners(so, sp, record):
    R, pair = pages(so, sp)
    index = defaultdict(set)

    def key(t, i):
        h = sum(t[3:])
        return (*[2 * a + h for a in (t + (0,) * 3)[:3]], t[3:].count(1), sum(t) - i)

    for t, v in so.items():
        for y in range(len(v["H"])):
            index[key(t, y)].add((t, y))
    rows = []
    for group, (S, T) in zip(("SO7", "Sp3"), pair):
        count = Counter()
        for (t, y), m in sorted((T - S).items()):
            assert m == 1 and t[2] >= 2
            count["sources"] += 1
            *w, k = key(t, y)
            q = set()
            for r in range(-t[3:].count(2), t[2] - 1):
                u = tuple(i - r for i in t[:3]) + (2,) * max(r, 0) + t[3 - min(r, 0) :]
                j = y + 1 - r
                q.add((u, j))
                assert T[u, j] >= R[u, j]
                if T[u, j] != R[u, j]:
                    assert (group, code(t), y, r, code(u), j) == (
                        "Sp3",
                        "ECCB",
                        9,
                        1,
                        "DBBBB",
                        9,
                    )
                    count["translate"] += 1
                count["shifts"] += 1
                count["nonzero"] += int(T[u, j] > 0)
                rows.append([group, code(t), y, r, code(u), j, T[u, j], R[u, j]])
            assert q == index[(*w, k - 1)]
        print(group, dict(count))
    output(
        "partners.csv",
        "group source Y shift target length final diagonal",
        rows,
        record,
    )


def inspect(record):
    sp = diagram(SP, "sp3")
    so = diagram(SO, "so7")
    partners(so, sp, record)
    # Each column uses the same conserved charges and has fixed twice left spin.
    raw = list(source(ROOT / "data/physical.csv.gz"))
    statistics = {}
    for name in (
        "SO7_classical",
        "Sp3_classical",
        "SO7_d1_out",
        "SO7_d1_in",
        "SO7_after",
        "Sp3_after",
        "SO7_outside_stable_after",
        "Sp3_outside_stable_after",
    ):
        print(name)
        m = {tuple(x.values())[:7]: x[name] for x in raw}
        k = compact_counts(m)
        a = Counter()
        for (j, e, x, y, z, u, v), n in m.items():
            if n:
                a[j, x + u, y + u, z + u, v, u] += n
        statistics[name] = (a, k)
    for i, tag in enumerate(("magnetic", "compact")):
        a, b, o, h, z, w, u, v = (row[i] for row in statistics.values())
        assert z == b == w
        assert a == z + h + o
        assert set(u) <= set(z) and set(v) <= set(z)
        assert set(o) <= set(a) and set(h) <= set(a)
        assert Counter({(*q[:-1], q[-1] - 1): n for q, n in o.items()}) == h
        data = []
        for t in sorted(a):
            for y in (a, b, z, w):
                assert y[t] >= 0
            assert 0 <= u[t] <= v[t] <= z[t]
            m = (*t[:-1], t[-1] - 1)
            k = (*t[:-1], t[-1] + 1)
            assert 0 <= o[t] <= a[m] and 0 <= h[t] <= a[k]
            data.append(
                [
                    *t,
                    a[t],
                    a[k],
                    a[m],
                    h[t],
                    o[t],
                    a[t] - o[t],
                    a[m] - o[t],
                    b[t],
                    z[t],
                    z[k],
                    z[m],
                    u[t],
                    v[t],
                ]
            )
        output(
            "physical-" + tag + ".csv.gz",
            "j 2R1_plus_2JL 2R2_plus_2JL 2R3_plus_2JL 2JR 2JL SO7_classical SO7_source_before SO7_target_before SO7_rank_in SO7_rank_out SO7_kernel_out SO7_cokernel_out Sp3_classical survivors incoming_space outgoing_space SO7_outside_leading Sp3_outside_leading",
            data,
            record,
        )
        if tag == "compact":
            line = (26, 10, 8, 8, 0)
            print("highest (4,3,3) row at j=26")
            print(*[x for x in data if tuple(x[:5]) == line], sep="\n")
            assert [z[(*line, k)] for k in (3, 2, 1)] == [224, 113, 17]
            assert [a[(*line, k)] for k in (3, 2, 1)] == [229, 120, 20]
    for f in ("outside", "SO7_simple", "Sp3_simple"):
        M = {
            tuple(row.values())[:7]: row[f]
            for row in source(ROOT / "data/marked.csv.gz")
        }
        print(f)
        cols = compact_counts(M)
        if f == "outside":
            output(
                "outside.csv",
                "j 2R1_plus_2JL 2R2_plus_2JL 2R3_plus_2JL 2JR 2JL copies",
                [(*k, n) for k, n in sorted(cols.items())],
                record,
            )
    print("complete")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError
    inspect("--record" in sys.argv)
