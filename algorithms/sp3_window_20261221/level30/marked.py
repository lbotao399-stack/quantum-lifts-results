"""Resolve every possible marked shift and compare every earlier physical charge."""

from collections import Counter, defaultdict
from pathlib import Path
from functools import cache
import csv, gzip, io, sys, hashlib
from span import simple

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
PAST = HERE.parents[1] / "so7_sp3_29_20261221"
sys.path.insert(0, str(PAST))
from compare import shape, code, shifted, moved, charges, source, strip, diagram


@cache
def weights(t):
    return {
        w[3:] + w[:3]: a
        for w, a in strip.weights(t).items()
        if 2 * sum(t) + sum(w[3:]) <= 30
    }


def expand(M):
    q = Counter()
    for (t, y), m in M.items():
        if m:
            for w, h in weights(t).items():
                q[charges(w, y)] += m * h
    return q


def report(name, columns, data, record):
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(columns.split())
    w.writerows(data)
    raw = buf.getvalue().encode()
    p = DATA / name
    if record:
        p.write_bytes(gzip.compress(raw, mtime=0) if name.endswith(".gz") else raw)
    assert raw == (
        gzip.decompress(p.read_bytes()) if name.endswith(".gz") else p.read_bytes()
    )
    print(name, hashlib.sha256(raw).hexdigest())


def orders(A, record):
    def length(key):
        return Counter(
            {(t, i): h for t, v in A.items() for i, h in enumerate(v[key]) if h}
        )

    T, U, S = map(length, ["H", "stable", "stable_image"])
    R = Counter({((), 0): 1})
    for s, y, n, k in map(str.split, open(DATA / "cartan.txt")):
        i = shape(s), int(y)
        assert i not in R and 0 <= int(k) <= min(S[i], int(n))
        R[i] = int(k)
    assert len(R) == 1104 and not (S - U) and not (S - T) and not (R - S)
    first = Counter({(shape(t), y): h for (t, y), h in simple().items()})
    gain = Counter()
    steps = []
    for (t, y), n in (U - R).items():
        seen = False
        if len(t) >= 3:
            for r in range(1, t[2] - 1):
                u = shifted(t, r)
                assert u in A and y >= r
                k = y - r
                if not T[u, k]:
                    continue
                assert {moved(w, r): v for w, v in weights(t).items()} == weights(u)
                assert all(charges(moved(w, r), k) == charges(w, y) for w in weights(t))
                m = first[t, y] if r == 1 else 0
                if m:
                    seen = True
                    assert m == T[u, k] and not S[u, k]
                    gain[u, k] += m
                steps.append(
                    (
                        code(t),
                        y,
                        U[t, y],
                        R[t, y],
                        S[t, y],
                        r,
                        code(u),
                        k,
                        T[u, k],
                        m,
                        n - (S[t, y] - R[t, y]) - first[t, y],
                        sum(weights(t).values()),
                    )
                )
        assert not first[t, y] or seen
    assert len({(s, y) for s, y, *_ in steps}) == 36
    assert {(code(t), y) for t, y in S - R} <= {(s, y) for s, y, *_ in steps}
    assert (
        not ((first + S) - U) and not ((gain + S) - T) and expand(first) == expand(gain)
    )
    left = T - S - gain
    assert left == Counter(
        {(shape(s), 9): 1 for s in "CBBBB CBBBBA CCBBB DBBBB CCCBB DCBBB".split()}
    ) + Counter({(shape(s), 10): 1 for s in "ECCAA EDCAA FCCAA".split()})
    for t, y in gain:
        if y == 9:
            u = shape("EBBB")
            assert len(t) >= len(u) and all(
                a - b in (0, 1) for a, b in zip(t, u + (0,) * (len(t) - len(u)))
            )
        else:
            assert y == 11
            if code(t) == "EEBB":
                assert not A[t]["products"][11]
            else:
                assert A[t]["products"][11] == gain[t, y]

    def minimum(t):
        return 2 * sum(t) + sum(t[3:])

    assert {code(t) for t, y in left if minimum(t) <= 26} == {"CBBBB"}
    assert {code(t) for t, y in T if 0 < minimum(t) <= 4} == {"B"}
    assert minimum(shape("CBBBB")) == 26 and T[shape("B"), 2] == 1
    # Pieri with the quadratic row. Inspect every output that reaches this window.
    u = shape("CBBBB")
    dest = set()
    for t in A:
        if sum(t) == sum(u) + 2 and len(u) <= len(t) <= len(u) + 1:
            if all(
                t[i] >= v >= (t[i + 1] if i + 1 < len(t) else 0)
                for i, v in enumerate(u)
            ):
                dest.add(t)
    assert {code(t) for t in dest} == {"DCBBB", "EBBBB"}
    assert all(t[2] == 2 and gain[t, 11] == T[t, 11] == 1 for t in dest)
    assert sum(sum(weights(t).values()) for t in dest) == 18
    print("shift tests", len(steps), "input types", len({(s, y) for s, y, *_ in steps}))
    report(
        "orders.csv",
        "input Y stable diagonal leading order target length survivors simple constant_kernel components",
        sorted(steps),
        record,
    )
    return T, U, R, S, first, left


def main(record):
    A = diagram(HERE, "sp3")
    T, U, R, S, first, left = orders(A, record)
    totals, raw, diag, leading, gain, out = map(expand, (T, U, R, S, first, left))
    native = Counter()
    for row in source(DATA / "sp3.csv.gz"):
        j, *w, y = tuple(row.values())[:7]
        a = charges(tuple(w), y)
        assert a[0] == j
        native[a] += row["classical"]
    assert native == totals
    old = {tuple(z.values())[:7]: z for z in source(PAST / "data/marked.csv.gz")}
    fields = "survivors inputs diagonal Sp3_leading Sp3_simple Laurent_image Laurent_kernel outside".split()
    levels = defaultdict(Counter)
    rows = []
    for a in sorted(native):
        j = a[0]
        b = leading[a] + gain[a]
        v = (totals[a], raw[a], diag[a], leading[a], gain[a], b, raw[a] - b, out[a])
        assert min(v) >= 0 and b + out[a] == totals[a] and leading[a] >= diag[a]
        if j < 30:
            prior = old.pop(a)
            assert tuple(prior[x] for x in fields) == v
        levels[j].update(dict(zip(fields, v, strict=True)))
        rows.append((*a, *v))
    assert not old and (set(raw) | set(out)) <= set(native)
    assert (totals.total(), leading.total(), gain.total(), out.total()) == (
        20623082,
        20616249,
        5963,
        870,
    )
    assert levels[30]["outside"] == 549 and levels[30]["Sp3_simple"] == 2988
    print("at 30", dict(levels[30]))
    print(
        "through 30",
        list(map(sum, list(zip(*rows))[7:])),
        "outside at",
        len(out),
        "charges",
    )
    report(
        "marked.csv.gz", "j 2E 2R1 2R2 2R3 2JL 2JR " + " ".join(fields), rows, record
    )
    report(
        "marked-levels.csv",
        "j " + " ".join(fields),
        ([j] + [v[t] for t in fields] for j, v in sorted(levels.items())),
        record,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError
    main(bool(sys.argv[1:]))
