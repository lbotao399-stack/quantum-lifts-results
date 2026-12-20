"""Expand Schur multiplicities, validate all archived parity blocks and count descendants."""

import csv
import gzip
import hashlib
import io
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import comb
from pathlib import Path

from characters import LIMIT, diagrams

DATA = Path(__file__).resolve().parents[1] / "su_full_jet_census_20261206" / "data"
DIGEST = {
    3: "23797320828c14b7a736661367f3815676d75ecea0f3d9b726be6cd3bfcd16ff",
    4: "28d95ddcf00341d29b6d8beea487eb49aa654a827cd2403c901f70b31c598f79",
}


@cache
def weights(t, k=0):
    if k == 5:
        return {(): 1} if not t else {}
    steps = [1] * len(t) if k < 2 else [x - y for x, y in zip(t, t[1:] + (0,))]
    out = Counter()
    for b in product(*(range(i + 1) for i in steps)):
        s = tuple(x - y for x, y in zip(t, b))
        if any(x < y for x, y in zip(s, s[1:])):
            continue
        s = tuple(x for x in s if x)
        for v, n in weights(s, k + 1).items():
            out[(sum(b),) + v] += n
    return dict(out)


def j(q):
    return 2 * sum(q) + q[0] + q[1]


def archived(N):
    data = gzip.decompress((DATA / f"su{N}-cochains.csv.gz").read_bytes())
    assert hashlib.sha256(data).hexdigest() == DIGEST[N]
    rows = csv.reader(io.StringIO(data.decode()))
    head = next(rows)
    assert head[-3:] == ["stable", "finite", "relations"]
    return rows


def aggregate(N, results):
    assert [tuple(r["t"]) for r in results] == list(diagrams(N))
    state = defaultdict(lambda: [0] * 4)
    for r in results:
        t = tuple(r["t"])
        qdata = [(q, m) for q, m in weights(t).items() if j(q) <= LIMIT[N]]
        assert qdata
        for y, (c, h, s, p) in enumerate(
            zip(r["C"], r["H"], r["stable"], r["products"], strict=True)
        ):
            exception = int(N == 3 and t == (7, 4, 4) and y == 10)
            assert 0 <= p <= s <= h and exception <= h - s
            for e in [1, -1]:
                a = c[int(e < 0)]
                if not a:
                    continue
                if e == (-1) ** y:
                    b, u, v = h - exception, s, p
                else:
                    b, u, v = exception, 0, 0
                assert b <= a
                for q, m in qdata:
                    d = state[q, y, e]
                    d[0] += a * m
                    d[1] += b * m
                    d[2] += u * m
                    d[3] += v * m
    return dict(state)


def translation(state, q, y, e):
    def get(a, b):
        u = (q[0] - a, q[1] - b) + q[2:]
        if not any(u):
            return [0] * 3
        return state.get((u, y, e), (0, 0, 0, 0))[1:]

    return [u + v - w for u, v, w in zip(get(1, 0), get(0, 1), get(1, 1))]


def expand(N, results):
    state = aggregate(N, results)
    zero = (0, 0, 0, 0)
    c = Counter()
    prev = Counter()
    seen = set()
    counts = Counter()
    columns = (
        "N",
        "j",
        "n_plus",
        "n_minus",
        "theta_1",
        "theta_2",
        "theta_3",
        "Y",
        "C",
        "stable_cochains",
        "finite_cochains",
        "finite_identities",
        "Q0_in",
        "Q0_out",
        "classical",
        "stable_image",
        "proper_products",
        "translations",
        "translated_stable",
        "translated_products",
        "outside_stable",
        "outside_products",
        "outside_products_and_translations",
    )
    stream = io.StringIO()
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(columns)
    for record in archived(N):
        n, level, a, b, f, g, i, y, e, stable, fin, rel = map(int, record)
        q = a, b, f, g, i
        assert n == N and level == j(q) <= LIMIT[N] and min(q) >= 0 and 0 <= y <= sum(q)
        assert e in (-1, 1) and (q, y, e) not in seen
        seen.add((q, y, e))
        dim, h, s, p = state.get((q, y, e), zero)
        assert dim == fin and fin + rel == stable
        left = prev[q, e]
        right = fin - left - h
        assert left >= 0 and right >= 0 and (y < sum(q) or right == 0)
        prev[q, e] = right
        t, u, v = translation(state, q, y, e)
        assert 0 <= v <= u <= t <= h and v <= p and u <= s and t - v <= h - p
        z = h - p - t + v
        if not level:
            assert z == h
        out.writerow(
            [
                n,
                level,
                *q,
                y,
                e,
                stable,
                fin,
                rel,
                left,
                right,
                h,
                s,
                p,
                t,
                u,
                v,
                h - s,
                h - p,
                z,
            ]
        )
        counts[q] += h
        c["blocks"] += 1
        c["zero_cochains"] += int(fin == 0)
        c["finite"] += fin
        c["relations"] += rel
        c["nonzero_blocks"] += int(h > 0)
        c["classical"] += h
        c["stable"] += s
        c["proper"] += p
        c["translations"] += t
        c["translation_product_intersection"] += v
        c["translation_stable_intersection"] += u
        c["outside_stable"] += h - s
        c["outside_proper"] += h - p
        c["joint_quotient"] += z
    assert not any(prev.values())
    cap = LIMIT[N]
    assert len(counts) == sum(
        (i + 1) * comb((cap - 3 * i) // 2 + 3, 3) for i in range(cap // 3 + 1)
    )
    assert len(seen) == sum(2 * (1 + sum(q)) for q in counts)
    c["charges"] = len(counts)
    c["nonzero_charges"] = sum(v > 0 for v in counts.values())
    c["diagrams"] = len(results)
    data = stream.getvalue().encode()
    return data, dict(sorted(c.items()), csv_sha256=hashlib.sha256(data).hexdigest())
