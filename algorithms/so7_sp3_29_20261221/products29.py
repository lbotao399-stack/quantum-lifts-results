"""Every potential coefficient of a reduced relation, with both final pages."""

import csv, io, sys
from collections import Counter, defaultdict
from compare import (
    ROOT,
    code,
    shape,
    shifted,
    charges,
    contents,
    diagram,
    moved,
    source,
    emit,
)


def output(name, columns, data, record):
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(columns.split())
    w.writerows(data)
    emit(name, buf, record)


def pages(so, sp):
    R = Counter({((), 0): 1})
    for row in (ROOT / "data/cartan.txt").read_text().splitlines():
        s, y, h, n = row.split()
        t = shape(s)
        assert (t, int(y)) not in R and int(h) >= int(n)
        R[t, int(y)] = int(n)
    assert len(R) == 895
    # Use targets of the first arrows. The unhit orthogonal lines at Y=10
    # are the five classes isolated by the independent product calculation.
    keep = set("DCCB DCCBA DDCB ECCB ECCAA".split())
    incoming = Counter()
    outgoing = Counter()
    for t, v in so.items():
        for y, m in enumerate(v["H"]):
            k = m - v["stable_image"][y]
            if k and y in (8, 10):
                h = k - int(y == 10 and code(t) in keep)
                incoming[shifted(t), y] += h
                outgoing[t, y] = h
    pages = []
    for tab in (so, sp):
        S = Counter()
        T = Counter()
        for t, v in tab.items():
            for y, m in enumerate(v["H"]):
                S[t, y] = v["stable_image"][y] - (incoming[t, y] if tab is so else 0)
                T[t, y] = m - (incoming[t, y] + outgoing[t, y] if tab is so else 0)
                assert T[t, y] >= S[t, y] >= R[t, y]
        pages.append((S, T))
    return R, pages


def orders(so, sp):
    R, ((B, b), (C, c)) = pages(so, sp)
    assert C - R == Counter({(shape(t), 12): 1 for t in ("HCC", "GDC", "FDCA")})
    first = set("FCC FDC GCC FCCA GDC GCCA FDCA FDD".split())
    assert B - C == Counter({(shape(t), 10): 1 for t in first}) + Counter(
        {(shape("GCCA"), 12): 1}
    )
    assert not C - B
    U = Counter()
    steps = []
    for t, x in so.items():
        assert x["stable"] == sp[t]["stable"]
        for y, n in enumerate(x["stable"]):
            assert n >= B[t, y]
            if n:
                U[t, y] = n
            if n == R[t, y] or len(t) < 3:
                continue
            for r in range(1, t[2] - 1):
                u = shifted(t, r)
                k = y - r
                if b[u, k] + c[u, k]:
                    steps.append(
                        (
                            code(t),
                            y,
                            n,
                            R[t, y],
                            B[t, y],
                            C[t, y],
                            r,
                            code(u),
                            k,
                            b[u, k],
                            c[u, k],
                        )
                    )
    dim = {(s, y, r) for s, y, *_, r, t, k, v, w in steps}
    assert dim == (
        {(s, 10, 1) for s in first | set("DCCB DCCBA DDCB ECCB".split())}
        | {(s, 12, 1) for s in ("HCC", "GDC", "FDCA", "GCCA")}
        | {(s, 10, 2) for s in ("EDD", "DDDA", "FDD", "EED", "EDDA")}
        | {("EED", 12, 2)}
    )
    O = Counter({(shape(t), 12): 1 for t in ("HCC", "GDC", "FDCA")})
    P = O + (B - C)
    out = []
    for T, S, V in ((b, B, O), (c, C, P)):
        gain = Counter({(shifted(t), y - 1): k for (t, y), k in V.items()})
        assert not (S + gain) - T
        out.append(T - S - gain)
    assert B + O == C + P
    q = Counter({(shape(s), 10): 1 for s in "DCCB ECCB DDCB DCCBA ECCAA".split()})
    assert out[0] == q
    assert out[1] == Counter(
        {(shifted(t), 9) if code(t) != "ECCAA" else (t, 10): 1 for t, y in q}
    )
    return U, R, B, C, O, P, out, sorted(steps)


def expand(M):
    vals = Counter()
    for (t, y), n in M.items():
        if not n:
            continue
        for w, h in contents(t).items():
            vals[charges(w, y)] += n * h
    return vals


def main(record):
    so, sp = diagram(ROOT, "so7"), diagram(ROOT, "sp3")
    U, R, B, C, O, P, out, steps = orders(so, sp)
    output(
        "orders.csv",
        "input Y stable diagonal SO7_leading Sp3_leading order target length SO7_final Sp3_final",
        steps,
        record,
    )
    for v in steps:
        print(*v)
    for t, y in P:
        u = shifted(t)
        assert {moved(w): h for w, h in contents(t).items()} == contents(u)
        assert all(charges(moved(w), y - 1) == charges(w, y) for w in contents(t))
    raw, diag, b, c, o, p, x, z = map(expand, (U, R, B, C, O, P, *out))
    assert x == z and b + o == c + p
    data = []
    levels = defaultdict(Counter)
    fields = "survivors inputs diagonal SO7_leading Sp3_leading SO7_simple Sp3_simple Laurent_image Laurent_kernel outside"
    for row in source(ROOT / "data/physical.csv.gz"):
        w = tuple(row.values())[:7]
        total = row["SO7_after"]
        assert total == row["Sp3_after"] == b[w] + o[w] + x[w] == c[w] + p[w] + z[w]
        assert x[w] + o[w] == row["SO7_outside_stable_after"]
        assert z[w] + p[w] == row["Sp3_outside_stable_after"]
        image = total - x[w]
        values = (
            total,
            raw[w],
            diag[w],
            b[w],
            c[w],
            o[w],
            p[w],
            image,
            raw[w] - image,
            x[w],
        )
        assert min(values) >= 0
        data.append((*w, *values))
        levels[w[0]].update(dict(zip(fields.split(), values, strict=True)))
    assert raw.total() == 15428507 and (x.total(), o.total(), p.total()) == (
        321,
        345,
        2975,
    )
    assert (b + o).total() == 12412619 and raw.total() - (b + o).total() == 3015888
    assert set(raw) | set(x) <= {z[:7] for z in data}
    print(
        "cumulative",
        list(map(sum, list(zip(*data))[7:])),
        "outside at",
        len(x),
        "charges",
    )
    output("marked.csv.gz", "j 2E 2R1 2R2 2R3 2JL 2JR " + fields, data, record)
    output(
        "marked-levels.csv",
        "j " + fields,
        ([j] + [v[t] for t in fields.split()] for j, v in sorted(levels.items())),
        record,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError
    main(bool(sys.argv[1:]))
