"""Match compact charges and certify the induced maps through the first quotient."""

from collections import Counter, defaultdict
import csv
import io

import physical
from lowering import lifts, signed_dim
from window import code, shape, level, decompose


def match(rows, new, cartan, write):
    def charges(t):
        tail = sum(t[3:])
        return tuple(2 * i + tail for i in (t + (0, 0, 0))[:3]) + (t[3:].count(1),)

    source, dest = shape("FFF"), shape("EEEB")
    assert decompose(source, 36) == {(0, 0, 6, 6, 6): 1}
    assert decompose(dest, 36) == {(1, 1, 5, 5, 5): 1}
    assert (signed_dim(rows[source], 11, 1), rows[source]["stable"][11]) == (2, 1)
    assert (signed_dim(rows[dest], 11, 1), rows[dest]["stable"][11]) == (11, 11)
    assert (cartan[source, 11], cartan[dest, 11]) == (0, 9)
    index = defaultdict(set)
    for u in rows:
        for m in range(sum(u) + 1):
            index[charges(u), sum(u) - m].add((u, m))

    paths = []
    positions = Counter()
    for t in sorted(new):
        v = rows[t]
        for y in range(sum(t) + 1):
            for b in (0, 1):
                h = signed_dim(v, y, b)
                stable = v["stable"][y] if y % 2 == b else 0
                copies = h - stable
                if not copies:
                    continue
                assert copies > 0 and t[2] >= 2
                positions[code(t), y, b] = copies
                translated = lifts(t, y, b)
                assert len(translated) <= copies
                proper = v["proper_by_sign"][y][b]
                paired = (t, y, b) == (source, 11, 1)
                assert not paired or copies == 1
                p = t[3:].count(2)
                matched = set()
                for r in range(-p, t[2] - 1):
                    u = (
                        tuple(x - r for x in t[:3])
                        + (2,) * (p + r)
                        + (1,) * t[3:].count(1)
                    )
                    m = y + 1 - r
                    assert u in new and 0 <= m <= sum(u) and level(u) == 36
                    matched.add((u, m))
                    size = signed_dim(rows[u], m, b)
                    lower = cartan[u, m] if b == m % 2 else 0
                    image = int(paired and r == 1)
                    assert not image or (u, m, b) == (dest, 11, 1)
                    after = size - int((u, m, b) in ((source, 11, 1), (dest, 11, 1)))
                    assert 0 <= lower <= after
                    if paired:
                        route = "rank one" if image else "source removed"
                    elif size == lower:
                        route = "injective"
                    elif len(translated) == copies:
                        route = "translate " + " ".join(translated)
                    else:
                        assert proper == h, (code(t), y, b, r, code(u), size, lower)
                        route = "proper"
                    paths.append(
                        [
                            code(t),
                            y,
                            (-1) ** b,
                            copies,
                            r,
                            code(u),
                            m,
                            size,
                            lower,
                            image,
                            copies - int(paired),
                            after,
                            route,
                        ]
                    )
                assert matched == index[charges(t), sum(t) - y - 1]
    assert sum(row[9] for row in paths) == 1
    buf = io.StringIO()
    wr = csv.writer(buf, lineterminator="\n")
    wr.writerow(
        [
            "t",
            "Y",
            "C",
            "outside_stable",
            "dotted_shift",
            "target_t",
            "target_Y",
            "target_dimension",
            "Cartan_rank",
            "d1_rank",
            "outside_stable_after_d1",
            "target_after_d1",
            "test",
        ]
    )
    wr.writerows(sorted(paths))
    physical.store("partners.csv", buf.getvalue().encode(), write)
    print(
        "New outside stable",
        len(positions),
        "positions",
        sum(positions.values()),
        "copies",
    )
    for label, test in [
        ("Physical", lambda r: True),
        ("Formal", lambda r: r[4] > 0),
        ("First", lambda r: r[4] == 1),
        ("Second", lambda r: r[4] == 2),
    ]:
        seq = list(filter(test, paths))
        print(
            label,
            len(seq),
            "shifts",
            sum(bool(v[7]) for v in seq),
            "nonempty",
            sum(bool(v[10] * v[11]) for v in seq),
            "nonempty after first",
            sum(v[7] > v[8] for v in seq),
            "above Cartan",
        )
    for v in sorted(paths):
        if v[7] > v[8]:
            print("Check", *v)
