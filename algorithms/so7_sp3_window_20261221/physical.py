"""Complete adjacent charge spaces and first-map harmonic reductions at both ends."""

import sys
from collections import Counter, defaultdict
from saturation import compact_counts, output, read_diagonal
from compare import (
    source,
    ROOT,
    SP,
    SO,
    diagram,
    shape,
    code,
)


def test_targets(so, R):
    index = defaultdict(set)
    for t, v in so.items():
        n = sum(t[3:])
        z = tuple(2 * i + n for i in (t + (0,) * 3)[:3]) + (t[3:].count(1),)
        for y in range(len(v["H"])):
            index[z, sum(t) - y].add((t, y))
    expected = {(shape("EDD"), 12), (shape("DCCB"), 11), (shape("CBBBB"), 10)}
    assert index[(10, 8, 8, 0), 1] == expected
    print("SO7 remaining compact partners")
    for t, y in sorted(expected):
        h = so[t]["H"][y]
        assert h == R[t, y]
        print(code(t), y, h)


def inspect(record):
    sp = diagram(SP, "sp3")
    so = diagram(SO, "so7")
    R = read_diagonal(sp)
    test_targets(so, R)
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
    print("complete")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError
    inspect("--record" in sys.argv)
