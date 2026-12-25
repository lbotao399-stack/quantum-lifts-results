"""Every native first pair, every marked order and the two physical characters."""

from collections import Counter, defaultdict
from pathlib import Path
from functools import cache
from hashlib import sha256
import csv, gzip, io, sys
from replay import HERE, ALG, PAIR, OTHER, level
from compare import diagram, charges, shifted, moved, source, strip, shape, code
from limits import vertical

DATA = HERE / "data"


@cache
def weights(t):
    return {
        u[3:] + u[:3]: n
        for u, n in strip.weights(t).items()
        if 2 * sum(t) + sum(u[3:]) <= 30
    }


def output(name, header, rows, record):
    stream = io.StringIO()
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(header.split())
    out.writerows(rows)
    raw = stream.getvalue().encode()
    f = DATA / name
    if record:
        f.write_bytes(gzip.compress(raw, mtime=0) if name.endswith(".gz") else raw)
    assert raw == (
        gzip.decompress(f.read_bytes()) if name.endswith(".gz") else f.read_bytes()
    )
    print(name, sha256(raw).hexdigest())


def column(d, k):
    return Counter({(t, y): n for t, v in d.items() for y, n in enumerate(v[k]) if n})


def physical(C):
    dest = Counter()
    for (t, y), v in C.items():
        if v:
            for w, n in weights(t).items():
                dest[charges(w, y)] += n * v
    return dest


def projections():
    import first

    P = first.P

    def one(dual):
        P.dual = dual
        z = Counter()
        X = {shape(a): first.fresh(shape(a)) for a in ("DBBBA", "CBBBAA")}
        assert all(len(x) == 1 for x in X.values())
        for d in range(11, 15):
            for t, cols in X.items():
                assert sum(t) == d and level(t) <= 30
                for v in cols:
                    assert P.swap(v, 0) == v
                    for h in range(d - 9):
                        part = P.prefix(v, h)
                        for i in range(2, d - 9):
                            if part and i != h + 1:
                                assert not P.inc(part.copy(), P.swap(part, i))
                z[t] += len(cols)
            if d < 14:
                X = {t: v for t, v in P.step(X).items() if level(t) <= 30}
        return +z

    try:
        z = one(False)
        assert z == one(True)
        return z
    finally:
        P.dual = False


def first_images(B, T, R, record):
    lower = projections()
    out = Counter()
    hits = Counter()
    rows = []
    for (t, y), m in sorted((T - B).items()):
        if t[2] < 3:
            continue
        u = shifted(t)
        if y == 11:
            assert code(t) in ("EDCB", "FCCB") and m == 1
            continue
        assert y in (8, 10)
        if y == 8:
            assert m == 1 and vertical(shape("CCC"), t)
            k = 1
        else:
            k = lower.pop(u, 0)
        assert k == min(m, B[u, y] - R[u, y]), (code(t), y, m, k, B[u, y] - R[u, y])
        assert {moved(w): h for w, h in weights(t).items()} == weights(u)
        if k:
            out[t, y] = k
            hits[u, y] = k
        rows.append(
            [code(t), y, code(u), m, B[u, y] - R[u, y], k, k * sum(weights(t).values())]
        )
    assert not lower and not (hits - B)
    output(
        "arrows.csv",
        "source length target outside_stable stable_minus_diagonal rank components",
        rows,
        record,
    )
    perm = T - B - out
    assert perm == Counter(
        {(t, 11): n for (t, y), n in (T - B).items() if y == 11}
    ) + Counter(
        {
            (t, 10): sum(vertical(shape(a), t) for a in ("DCCB", "ECCAA"))
            for t, y in T
            if y == 10
        }
    )
    assert not (hits + out - T)
    return out, hits


def marked(U, R, pages, record):
    sys.path.insert(0, str(OTHER))
    from span import simple

    simpleB = Counter(
        {
            (shape(k), 12): m
            for k, m in dict(
                HCC=1, GDC=1, FDCA=1, EDCB=1, FCCB=1, FED=1, GDD=1, ICC=1, HDC=2, GEC=2
            ).items()
        }
    )
    simpleC = Counter({(shape(k), y): m for (k, y), m in simple().items()})
    B, C = pages
    assert B[0] + simpleB == C[0] + simpleC
    rows = []
    seen = set()
    for (t, y), n in sorted((U - R).items()):
        if len(t) < 3:
            continue
        for r in range(1, t[2] - 1):
            u = shifted(t, r)
            k = y - r
            if not any(F[u, k] for _, F in pages):
                continue
            seen.add((t, y))
            assert {moved(w, r): h for w, h in weights(t).items()} == weights(u)
            assert all(charges(w, y) == charges(moved(w, r), k) for w in weights(t))
            a, b = B[0][t, y], C[0][t, y]
            residual = U[t, y] - a - simpleB[t, y]
            assert residual == U[t, y] - b - simpleC[t, y] >= 0
            rows.append(
                [
                    code(t),
                    y,
                    U[t, y],
                    R[t, y],
                    a,
                    b,
                    r,
                    code(u),
                    k,
                    B[1][u, k],
                    C[1][u, k],
                    simpleB[t, y] if r == 1 else 0,
                    simpleC[t, y] if r == 1 else 0,
                    residual,
                    sum(weights(t).values()),
                ]
            )
    output(
        "orders.csv",
        "input Y stable diagonal SO7_leading Sp3_leading order target length SO7_final Sp3_final SO7_simple Sp3_simple common_kernel components",
        rows,
        record,
    )
    print("orders", len(seen), len(rows))
    assert len(seen) == 36 and len(rows) == 41
    other = {
        (r["input"], int(r["Y"]), int(r["order"])): r
        for r in csv.DictReader((OTHER / "data/orders.csv").open())
    }
    for s, y, univ, diag, lb, lc, r, u, k, tb, tc, gb, gc, kernel, w in rows:
        row = other.pop((s, y, r), None)
        if row is None:
            assert not tc and not gc and univ - diag == kernel
            continue
        assert row.pop("target") == u
        assert [
            int(row[c])
            for c in "stable diagonal leading length survivors simple constant_kernel components".split()
        ] == [univ, diag, lc, k, tc, gc, kernel, w]
    assert not other
    for (S, T), gain in zip(pages, (simpleB, simpleC)):
        assert not (R - S) and set(S + gain - R) <= seen
        assert not (S + gain - U) and not (S - T)
        final = Counter()
        for (t, y), n in gain.items():
            v = shifted(t)
            assert (t, y) in seen and not S[v, y - 1] and T[v, y - 1] == n
            final[v, y - 1] += n
        assert physical(gain) == physical(final)
        assert not (final + S - T)
    return simpleB, simpleC


def compare(record):
    so = diagram(HERE, "so7")
    sp = diagram(OTHER, "sp3")
    assert len(so) == 424 and so.keys() == sp.keys()
    U = column(so, "stable")
    assert U == column(sp, "stable")
    R = Counter({((), 0): 1})
    for v in (OTHER / "data/cartan.txt").read_text().splitlines():
        s, y, n, k = v.split()
        R[shape(s), int(y)] = int(k)
    S = column(so, "stable_image")
    T = column(so, "H")
    A = column(sp, "stable_image")
    D = column(sp, "H")
    out, hits = first_images(S, T, R, record)
    B = S - hits
    L = T - out - hits
    pages = [(B, L), (A, D)]
    g, h = marked(U, R, pages, record)
    assert physical(L) == physical(D) and physical(B + g) == physical(A + h)
    left, right = Counter(), Counter()
    for (t, y), n in out.items():
        for q, m in weights(t).items():
            left[q, y] += m * n
            right[moved(q), y] += m * n
    names = "SO7_classical Sp3_classical SO7_d1_out SO7_d1_in SO7_after Sp3_after SO7_outside_stable_after Sp3_outside_stable_after"
    marks = "inputs diagonal SO7_leading Sp3_leading SO7_simple Sp3_simple Laurent_image Laurent_kernel outside"
    fields = (names + " " + marks).split()
    native = []
    chargeset = defaultdict(Counter)
    for a, b in zip(
        source(DATA / "so7.csv.gz"), source(OTHER / "data/sp3.csv.gz"), strict=True
    ):
        base = list(a.values())[:7]
        assert base == list(b.values())[:7]
        j, *w, y = base
        q = tuple(w)
        u = left.pop((q, y), 0)
        v = right.pop((q, y), 0)
        assert v <= a["stable_image"] and u <= a["outside_stable"]
        x, z = a["classical"], b["classical"]
        row = [x, z, u, v, x - u - v, z, a["outside_stable"] - u, b["outside_stable"]]
        native.append(base + row)
        c = charges(q, y)
        assert j == c[0] == c[1] + c[5] and c[1] == sum(c[2:5]) + 2 * c[5]
        chargeset[c].update(dict(zip(names.split(), row, strict=True)))
    assert not left and not right
    output(
        "native.csv.gz",
        "j n_plus n_minus theta_1 theta_2 theta_3 length " + names,
        native,
        record,
    )
    raw, plane, lb, lc, gb, gc, total = map(physical, (U, R, B, A, g, h, L))
    assert set(raw) | set(total) <= set(chargeset)
    earlier = {tuple(v.values())[:7]: v for v in source(PAIR / "data/marked.csv.gz")}
    check = {tuple(v.values())[:7]: v for v in source(OTHER / "data/marked.csv.gz")}
    rows = []
    levels = defaultdict(Counter)
    for c, k in sorted(chargeset.items()):
        j = c[0]
        final = lb[c] + gb[c]
        assert final == lc[c] + gc[c] and final <= min(total[c], raw[c])
        assert k["SO7_after"] == k["Sp3_after"] == total[c]
        assert (
            total[c] - lb[c] == k["SO7_outside_stable_after"]
            and total[c] - lc[c] == k["Sp3_outside_stable_after"]
        )
        k.update(
            dict(
                zip(
                    marks.split(),
                    [
                        raw[c],
                        plane[c],
                        lb[c],
                        lc[c],
                        gb[c],
                        gc[c],
                        final,
                        raw[c] - final,
                        total[c] - final,
                    ],
                    strict=True,
                )
            )
        )
        for ent in [check.pop(c)] + ([earlier.pop(c)] if j < 30 else []):
            assert total[c] == ent["survivors"] and all(
                k[i] == ent[i] for i in marks.split() if i in ent
            )
        rows.append(list(c) + [k[v] for v in fields])
        levels[j].update(k)
        levels[j].update(
            dict(
                charges=1,
                support=int(total[c] > 0),
                classical_differences=int(k["SO7_classical"] != k["Sp3_classical"]),
                leading_differences=int(lb[c] != lc[c]),
            )
        )
    assert not earlier and not check
    output(
        "physical.csv.gz", "j 2E 2R1 2R2 2R3 2JL 2JR " + " ".join(fields), rows, record
    )
    order = "charges support classical_differences leading_differences".split() + fields
    output(
        "levels.csv",
        "j " + " ".join(order),
        ([j] + [v[t] for t in order] for j, v in sorted(levels.items())),
        record,
    )
    summary = sum(levels.values(), Counter())
    assert summary["SO7_d1_out"] == 9568 and summary["SO7_d1_in"] == 9568
    assert (
        summary["classical_differences"] == 1668
        and summary["leading_differences"] == 841
    )
    assert summary["charges"] == 51784 and summary["outside"] == 870
    assert summary["SO7_after"] == summary["Sp3_after"] == 20623082
    assert summary["SO7_simple"] == 1388 and summary["Sp3_simple"] == 5963
    assert summary["Laurent_kernel"] == 5636478
    print("30", dict(levels[30]))
    print("cumulative", dict(sum(levels.values(), Counter())))
    return pages, R, total


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError
    compare(bool(sys.argv[1:]))
