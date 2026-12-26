"""Independent finite-flavour projections of all local ranks through 34."""

from collections import defaultdict
import csv
from functools import cache
import gzip
from hashlib import sha256
from io import StringIO
from math import lcm
from pathlib import Path
import sys

from groups import GROUPS, eigen, fixed, tag
from mixed import rows

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "level34"))
from review34 import integers, compact_table, DATA, PREVIOUS, MARKED  # noqa: E402


def add(a, b, m=1):
    for i, z in enumerate(b):
        a[i] += m * z


def zero():
    return [0] * 16


def signed():
    a = {}
    for s in integers(PREVIOUS / "physical.csv.gz"):
        a[s[:7]] = s[7:]
    assert len(a) == 79579
    for s in integers(MARKED / "data/physical.csv.gz"):
        b, c, f, g, n, h, x, y = a.pop(s[:7])
        k, m, u, v, d, t, q, w, z = s[7:]
        assert n == h == m == c == b - f - g and x == n - u and y == n - v
        yield s[:7], (k, b, f, g, c, u, v, 0, d, t, h, q, w, z, 0, z)
    assert not a
    for s in integers(DATA / "physical.csv.gz"):
        yield s[:7], s[7:]


def characters():
    # Route one: from the original magnetic rows, then right-spin differences.
    a = defaultdict(zero)
    for (j, en, x, y, z, e, b), v in signed():
        assert en == j - e and x + y + z + 3 * e == j and (x - y) % 2 == 0
        add(a[j, e, b, (x - y) // 2], v)
    b = defaultdict(dict)
    for (j, e, r, i), v in a.items():
        if r < 0:
            continue
        assert v == a[j, e, -r, i] == a[j, e, r, -i]
        z = v.copy()
        add(z, a.get((j, e, r + 2, i), zero()), -1)
        assert min(z) >= 0
        if any(z):
            b[j, e, r][i] = z
    assert max(abs(i) for q in b.values() for i in q) <= 17
    return b


@cache
def coefs(g):
    f = {j: eigen(g, j) for j in range(-17, 18)}
    m = lcm(*(x.denominator for x in f.values()))
    return {j: int(m * x) for j, x in f.items()}, m


def average(g, a):
    v = zero()
    f, m = coefs(g)
    for j, u in a.items():
        add(v, u, f[j])
    out = [i // m for i in v]
    assert all(i >= 0 and i % m == 0 for i in v)
    return out


def project(g, ch, compact):
    # Route two: first branch the Taylor modules, then the restricted compact tops.
    u = defaultdict(zero)
    for (j, x, y, z, r, e), v in compact.items():
        assert (x - y) % 2 == (y - z) % 2 == 0
        n = fixed(g, (x - y) // 2, (y - z) // 2)
        if n:
            add(u[j, e, r], v, n)
    w = {k: average(g, v) for k, v in ch.items()}
    assert {k: v for k, v in w.items() if any(v)} == u
    for (j, e, r), v in u.items():
        assert v[1] - v[2] - v[3] == v[4] == v[10]
        assert v[5] + v[7] + v[8] == v[6] + v[9] == v[11] == v[10] - v[13]
        assert v[0] == v[11] + v[12] and v[13] == v[14] + v[15]
        assert v[2] == u.get((j, e - 1, r), zero())[3]
    return u


def save(name, head, data, record):
    s = StringIO()
    f = csv.writer(s, lineterminator="\n")
    f.writerow(head.split())
    for row in data:
        assert len(row) == len(head.split())
        f.writerow(row)
    raw = s.getvalue().encode()
    path = HERE / "data" / name
    compressed = path.suffix == ".gz"
    if record:
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(gzip.compress(raw, mtime=0) if compressed else raw)
    assert raw == (
        gzip.decompress(path.read_bytes()) if compressed else path.read_bytes()
    )
    print(name, len(data), sha256(raw).hexdigest())


def main(record):
    ch = characters()
    cmp = compact_table()
    labels = "recipes B_classical first_out first_in C_classical B_leading C_leading B_simple B_double C_simple survivors marked relations outside mixed_parent outside_all_parent"
    joint = []
    levels = []
    overview = []
    print(
        "group through34: classical B, pairs, survivors, B simple, B double, C simple, marked, outside, outside all, new mixed generators"
    )
    for g in GROUPS:
        u = project(g, ch, cmp)
        sums = defaultdict(zero)
        total = zero()
        name = tag(g)
        low, quad, k, f, d, h, extra = rows(g)
        for (j, e, r), v in sorted(u.items()):
            assert v[14] == (f + d if (j, e, r) == (34, 2, 0) else 0)
            n = h if (j, e, r) == (34, 2, 0) else 0
            assert 0 <= n <= v[14] <= v[13]
            joint.append((name, j, e, r, *v, n, v[13] - n))
            add(sums[j], v, r + 1)
            add(total, v, r + 1)
        assert sums[30][13] == low and sums[4][10] == quad
        assert total[14] == f + d and total[7] == k
        assert total[1] - 2 * total[2] == total[10] and total[2] == total[3]
        for j, v in sorted(sums.items()):
            n = h if j == 34 else 0
            levels.append((name, j, *v, n, v[13] - n))
        assert total[13] - h == total[15] + extra
        overview.append((name, *total, low, quad, h, extra, total[13] - h))
        if g == ("C", 2):
            v = [x - y for x, y in zip(total, sums[34])]
            assert [v[i] for i in (10, 8, 9, 11, 13)] == [
                59424010,
                13,
                3385,
                59423526,
                484,
            ]
        if g == ("C", 1):
            assert total[13] == 2645 and total[14] == 45 and h == 45
        print(
            name, *(total[i] for i in (1, 2, 10, 7, 8, 9, 11, 13)), total[13] - h, extra
        )
    save(
        "overview.csv",
        "group " + labels + " primitive quadratic mixed_local extra outside_all",
        overview,
        record,
    )
    save("levels.csv", "group j " + labels + " mixed_local outside_all", levels, record)
    save(
        "charges.csv.gz",
        "group j 2JL 2JR " + labels + " mixed_local outside_all",
        joint,
        record,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise RuntimeError
    main(bool(sys.argv[1:]))
