"""Classical rank bounds, all first pairs, and the proper-factor check."""

from collections import Counter
from hashlib import sha256
import csv
import io
import sys

from charges import (
    HERE,
    OLD,
    START,
    base,
    changes,
    code,
    domain,
    earlier,
    lower,
    main,
    previous,
    sizes,
    stability,
)
from prefixes import start
import matrices
from jets import LOSSES
from four_rows import projection
from scalars import dimension

# Several archived experiments have a verify.py. Select the proof we use.
sys.path.insert(0, str(OLD))
import verify as inherited  # noqa: E402

assert inherited.HERE == OLD


def read_minors():
    out = {}
    with matrices.TABLE.open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == matrices.FIELDS
        for g, r, s, k, y, n, a, p, q in rows:
            key = g, int(r), int(s), k, int(y)
            assert key not in out and len(p) == len(q) == 64
            out[key] = int(n), int(a)
    return out


def beginning(t, r):
    # Used only in the two largest slot degrees. A weight with first
    # entry above the number of letters has no cochains in this length.
    return int(t[0] <= 2 * r + 2 and sum(i % 2 for i in t) == sum(t) - 2 * r - 2)


def build(book, last):
    old = inherited.incidents()
    changing = changes()
    by = {}
    stats = Counter()
    for g, first in START.items():
        for r in range(first, last + 1):
            for s in range(5):
                for t in sorted(domain(r, s)):
                    n = sizes(g, r, t)
                    u = previous(t)
                    key = g, r, s, t
                    if r == first:
                        ranks = tuple(base(g)[t]["ideal_out"][2 * r + 2 :])
                        stats["base"] += 1
                    elif earlier(r, s, t):
                        ranks = old[
                            g, min(r, 8), s - 1, (t[0] - 2 * max(r - 8, 0),) + t[1:]
                        ]
                        stats["earlier"] += 1
                    elif t not in changing.get((g, r, s), ()):
                        assert sizes(g, r - 1, u) == n
                        ranks = by[g, r - 1, s, u]
                        stats["unchanged"] += 1
                    else:
                        ranks = []
                        for i, v in enumerate(n):
                            y = 2 * r + 2 + i
                            if y < start(r, t):
                                assert i == 0 and s <= 1
                                ranks.append(v - beginning(t, r))
                                stats["first"] += 1
                            else:
                                size, a = book.pop((g, r, s, code(t), y))
                                assert size == v
                                ranks.append(a)
                                stats["minors"] += 1
                        ranks = tuple(ranks)
                        stats["changed"] += 1
                    assert len(n) == len(ranks) and not ranks[-1]
                    assert all(
                        x >= a + b and a >= 0
                        for x, a, b in zip(n, ranks, ranks[-1:] + ranks[:-1])
                    )
                    if s <= 1:
                        assert n[0] - ranks[0] == beginning(t, r)
                    if r > first and u in domain(r - 1, s):
                        assert all(
                            a >= b
                            for a, b in zip(ranks, by[g, r - 1, s, u], strict=True)
                        )
                    by[key] = ranks
    assert not book
    print("sources", dict(stats))
    return by


def shift(t):
    assert t[2] >= 3
    return tuple(x - 1 for x in t[:3]) + (2,) + t[3:]


def back(t):
    assert t[3] == 2
    return tuple(x + 1 for x in t[:3]) + t[4:]


def special(r):
    return {(2 * r - 1, 2, 2, 2), (2 * r, 2, 2, 2), (2 * r - 1, 3, 2, 2)}


def primitive(r):
    return (2 * r - 2, 3, 3, 2)


def neighbours(t, r):
    return t in special(r) or t == shift(primitive(r))


def check_lower(t, r, s, terms):
    # Only used for diagrams missing from the magnetic weight. No source
    # in this list at length above 2r+2 survives outside stable products.
    b, c = terms["B"], terms["C"]
    assert b[0] >= 0 and c[0] >= 0 and not any(c[1::2])
    if len(c) >= 3:
        assert b[2] == c[2]
        if s == 3:
            assert b[2] == dimension(t, r)
        else:
            assert s == 2 and len(t) <= 3
            if b[2]:
                z = projection(t, 1)
                assert z[-1] == b[2], (r, t, z, b, c)
                print("lower", r, code(t), *z)
    if len(b) >= 4:
        assert b[3] == 0
    if b[1]:
        assert b[1] == 1 and s in (3, 4)
        assert (
            t
            in {
                3: {(2 * r - 4, 5, 3), (2 * r - 3, 4, 3)},
                4: {(2 * r - 3, 3, 3), (2 * r - 5, 5, 3), (2 * r - 5, 3, 3, 2)},
            }[s]
        )
    return b[1]


def solve(r, by, emit=False):
    bounds = Counter()
    extra = Counter()
    outside = Counter()
    loss = Counter()
    hit = Counter()
    gain = Counter()
    slots = {}
    tests = Counter()
    for s in range(5):
        for t in sorted(domain(r, s)):
            terms = {}
            for group in "BC":
                v = sizes(group, r, t)
                a = by[group, r, s, t]
                terms[group] = [x - a[i - 1] - a[i] for i, x in enumerate(v)]
            if t not in main(r, s):
                assert t in lower(r, s)
                tests["lower"] += 1
                tests["lower hits"] += check_lower(t, r, s, terms)
                continue
            m = main(r, s)[t]
            slots[t] = s
            for group in "BC":
                for i, h in enumerate(terms[group]):
                    y = 2 * r + 2 + i
                    e = sum(t) - y
                    if i % 2:
                        if group == "C":
                            assert not h
                        if not h:
                            continue
                        assert t[2] >= 3
                        new = int(t == primitive(r) and e == 1)
                        outside[group, t, e + 1] = h
                        extra[t, e + 1] += new
                        hit[shift(t), e] += h - new
                    else:
                        ker = int(group == "C" and i == 2 and neighbours(t, r))
                        assert h >= ker
                        loss[group, t, e] = h - ker
                        if ker:
                            outside[group, t, e + 1] = ker
                            if t in special(r):
                                gain[back(t), e + 1] += ker
                    if r == START[group]:
                        b = base(group)[t]
                        assert h == b["ideal_H"][y]
                        if not i % 2:
                            assert h == b["stable"][y] - b["stable_image"][y]
                    if t in lower(r, s) and h:
                        if group == "C" and not i % 2:
                            assert not ker
                        if group == "B" and i % 2:
                            assert not new
                    bounds[group, s, e] += m * h
    assert len(gain) == 3 and list(extra.items()).count(((primitive(r), 2), 1)) == 1
    assert all(t in slots for t, e in hit + gain)
    assert len(slots) == sum(len(main(r, s)) for s in range(5))
    observed = Counter()
    ins = Counter()
    outs = Counter()
    div = Counter()
    report = []
    for t, s in sorted(slots.items()):
        m = main(r, s)[t]
        for e in range(9):
            y = sum(t) - e
            u = loss["B", t, e]
            v = loss["C", t, e]
            a = hit[t, e]
            b = gain[t, e]
            assert u + a == v - b, (r, s, t, e, u, a, v, b)
            observed[s, e] += m * v
            outs[e] += m * (outside["B", t, e] - extra[t, e])
            ins[e] += m * a
            div[e] += m * b
            if e == 0 and y % 2 == 0 and y > 2 * r:
                assert v == dimension(t, r)
            if y >= 2 * r + 1:
                report.append(
                    (
                        r,
                        s,
                        code(t),
                        m,
                        y,
                        e,
                        u,
                        v,
                        outside["B", t, e],
                        outside["C", t, e],
                        a,
                        b,
                        extra[t, e],
                    )
                )
    assert observed == Counter({key: row[r - 5] for key, row in LOSSES.items()})
    assert (
        main(r, 1)[(2 * r, 4, 1, 1)],
        loss["B", (2 * r, 4, 1, 1), 2],
        loss["C", (2 * r, 4, 1, 1), 2],
    ) == (13, 15, 15)
    assert div == Counter({2: 9, 3: 3})
    assert ins == Counter({e - 1: n for e, n in outs.items() if n})
    print(
        r,
        "B ranks from 4,3,2,1",
        *[outs[e] for e in (4, 3, 2, 1)],
        "C gains",
        div[2],
        div[3],
        dict(tests),
    )
    assert tests["lower hits"] == 5
    return (loss, outside, hit, gain, extra), report


def verify(last=9, write=False):
    by = build(read_minors(), last)
    series = {}
    records = []
    for r in range(5, last + 1):
        series[r], rows = solve(r, by)
        records.extend(rows)
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        "rank dots diagram copies Y excess B_loss C_loss B_outside C_outside B_in C_divide B_unpaired".split()
    )
    writer.writerows(records)
    data = out.getvalue().encode("ascii")
    path = HERE / "lengths.csv"
    if write:
        path.write_bytes(data)
    assert path.read_bytes() == data
    print("lengths.csv", len(records), sha256(data).hexdigest())
    return series


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise RuntimeError("enable assertions")
    stability()
    verify(write=bool(sys.argv[1:]))
