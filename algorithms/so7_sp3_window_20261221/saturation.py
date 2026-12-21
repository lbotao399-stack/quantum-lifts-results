"""Expand the common marked image and the two regular images at every physical weight."""

from compare import (
    ROOT,
    SP,
    SO,
    shape,
    code,
    diagram,
    contents,
    moved,
    charges,
    shifted,
    source,
    emit,
)
from itertools import permutations
from collections import Counter, defaultdict
import csv, io, sys


def output(name, columns, data, record):
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(columns.split())
    writer.writerows(data)
    emit(name, buf, record)


def read_diagonal(sp):
    R = Counter({((), 0): 1})
    count = 0
    for line in (ROOT / "data/cartan.txt").read_text().splitlines():
        s, y, h, k = line.split()
        a = shape(s), int(y)
        assert a not in R and int(h) >= int(k) >= 0
        R[a] = int(k)
        count += 1
    assert count == 641 and sum(R.values()) == 6962
    for t, x in sp.items():
        for i, h in enumerate(x["stable_image"]):
            assert R[t, i] == h, (code(t), i, h, R[t, i])
    return R


def ranks(sp, so, R):
    incoming = Counter()
    for t, x in so.items():
        for y, h in enumerate(x["H"]):
            outside = h - x["stable_image"][y]
            if outside and (code(t), y) != ("DCCB", 10):
                incoming[shifted(t), y] += outside
    diff = Counter()
    relations = Counter()
    steps = []
    for t, x in sp.items():
        assert x["stable"] == so[t]["stable"]
        for y, S in enumerate(x["stable"]):
            if not S:
                continue
            n = so[t]["stable_image"][y] - incoming[t, y]
            m = R[t, y]
            assert S >= n >= m
            if n > m:
                diff[t, y] = n - m
            relations[t, y] = S - n
            if S == m or len(t) < 3:
                continue
            for r in range(1, t[2] - 1):
                u = shifted(t, r)
                h = y - r
                if h < 0:
                    continue
                k = sp[u]["H"][h]
                l = so[u]["H"][h]
                if k + l:
                    steps.append([code(t), y, S, n, m, r, code(u), h, l, k])
    assert diff == Counter({(shape(t), 10): 1 for t in ("FCC", "GCC", "FDC", "FCCA")})
    assert {(a[0], a[5]) for a in steps} == {
        (s, 1) for s in ("FCC", "GCC", "FDC", "FCCA", "DCCB")
    } | {("EDD", 2), ("DDDA", 2)}
    for s, n in (("DCCB", 2), ("EDD", 0), ("DDDA", 0)):
        x = sp[shape(s)]
        p = sum(shape(s)) - 10
        c = x["checks"]
        assert (
            c["one"][str(p)][-1] == n
            and not c["two"].get(str(p - 2), [0])[-1]
            and not c["cross"].get(str(p - 2), 0)
        )
        assert x["ideal_H"][10] == x["stable"][10] - x["stable_image"][10]
    print("shifts")
    for a in sorted(steps):
        print(*a)
    return diff, relations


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


def partners(sp, R, record):
    def key(t, y):
        tail = sum(t[3:])
        return (*[2 * x + tail for x in (t + (0,) * 3)[:3]], t[3:].count(1), sum(t) - y)

    index = defaultdict(set)
    for t, x in sp.items():
        for y in range(len(x["H"])):
            index[key(t, y)].add((t, y))
    paths = []
    for t, x in sp.items():
        for y, h in enumerate(x["H"]):
            if h == R[t, y]:
                continue
            assert h == R[t, y] + 1 and y == 9 and t[2] == 2
            *k, u = key(t, y)
            matches = set()
            for r in range(-t[3:].count(2), 1):
                z = tuple(i - r for i in t[:3]) + t[3 - r :]
                a = y + 1 - r
                n = sp[z]["H"][a]
                assert n == R[z, a]
                matches.add((z, a))
                paths.append((code(t), y, r, code(z), a, n, R[z, a]))
            assert matches == index[(*k, u - 1)]
    assert len(paths) == 11 and sum(int(row[-1] > 0) for row in paths) == 4
    output(
        "partners.csv",
        "Sp3_source Y shift target length dimension diagonal",
        sorted(paths),
        record,
    )


def verify(record):
    sp = diagram(SP, "sp3")
    so = diagram(SO, "so7")
    R = read_diagonal(sp)
    diff, relations = ranks(sp, so, R)
    partners(sp, R, record)
    raw = Counter()
    zero = Counter()
    excess = Counter()
    quotient = Counter()
    for t, x in sp.items():
        for w, c in contents(t).items():
            for y, S in enumerate(x["stable"]):
                k = charges(w, y)
                raw[k] += S * c
                zero[k] += relations[t, y] * c
                if diff[t, y]:
                    assert charges(moved(w), y - 1) == k
                    excess[k] += diff[t, y] * c
            if t == shape("CBBBB"):
                quotient[charges(w, 9)] += c
    data = []
    dims = Counter()
    for r in source(ROOT / "data/physical.csv.gz"):
        k = tuple(list(r.values())[:7])
        h = r["SO7_after"]
        assert h == r["Sp3_after"]
        assert r["SO7_outside_stable_after"] == quotient[k]
        assert r["Sp3_outside_stable_after"] == quotient[k] + excess[k]
        assert raw[k] - zero[k] == h - quotient[k]
        data.append(
            [
                *k,
                h,
                raw[k],
                zero[k],
                h - quotient[k],
                h - quotient[k] - excess[k],
                excess[k],
                quotient[k],
            ]
        )
        dims[k] = h
    assert not ((set(raw) | set(quotient) | set(excess)) - set(dims))
    totals = [sum(v) for v in list(zip(*data))[7:]]
    print("dimensions", totals)
    assert totals == [4441142, 5278193, 837072, 4441121, 4440471, 650, 21]
    print("simple zeros", sum(v > 0 for v in excess.values()), "weights")
    print("outside products", sum(v > 0 for v in quotient.values()), "weights")
    for kind, table in [
        ("survivors", dims),
        ("order one", excess),
        ("outside", quotient),
    ]:
        print(kind)
        C = compact_counts(table)
        if kind == "outside":
            print(sorted(C.items()))
    output(
        "marked.csv.gz",
        "j 2E 2R1 2R2 2R3 2JL 2JR survivors stable_inputs common_Laurent_relations common_Laurent_image Sp3_reduced_image Sp3_simple_zeros outside_both",
        data,
        record,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError
    verify("--record" in sys.argv)
