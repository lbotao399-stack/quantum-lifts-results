"""Reconstruct the exact length ledger from the two field reports and the pinned BMN calculation."""

from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import csv, gzip, json, sys
import replay

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
ALG = HERE.parents[1]
PAST = ALG / "so7_sp3_29_20261221"
PINNED = ALG / "bmn_level_census_20261205/data/complete-Sp3.json"


def level(t):
    return 2 * sum(t) + sum(t[3:])


def pinned():
    raw = PINNED.read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "036d5a8ced78cfff390c0742852e4130d782e0a4f8560e2ce139735d14b6b2dd"
    )
    z = json.loads(raw)
    assert z["group"] == "Sp3" and z["level"] == 30
    assert not (z["fortuitous_quotient"] or z["proper_product_quotient"])
    return {
        tuple(i for i in v["weight"] if i): {15 - r["spin"]: r for r in v["ranks"]}
        for v in z["columns"]
    }


def ranks(report, first, prior):
    from dimensions import REGION, read, code, hooks

    R = {
        read(s): {k: {int(i): a for i, a in w.items()} for k, w in z.items()}
        for s, z in report["ranks"].items()
    }
    assert set(R) == {t for t in REGION if sum(t) < 15}
    for t, v in prior.items():
        for k, w in R[t].items():
            assert w == {int(i): a for i, a in v["checks"][k].items()}, (t, k)
    parts = []
    for m, tag in enumerate(("one", "two"), 1):
        raw = Counter()
        H = Counter()
        for t, v in R.items():
            prev = 0
            for i in range(1 + sum(t)):
                n, k, h = v[tag].get(i, (0, 0, 0))
                assert min(n, k, h) >= 0 and n == k + h + prev
                prev = k
                if n:
                    raw[t, i] = n
                if h:
                    H[t, i] = h
            assert not prev
        assert hooks(raw) == {
            (t, p, q): n
            for t, z in first.items()
            for (l, p, q), n in z.items()
            if l == m
        }
        parts.append(H)
    a, b = parts
    assert (sum(a.values()), sum(b.values())) == (2304, 410)
    pairs = {(t, i) for t, i in b if a[t, i + 1]}
    crossed = 0
    for t, v in R.items():
        for i, r in v["cross"].items():
            pairs.remove((t, i))
            assert 0 <= r <= min(a[t, i + 1], b[t, i])
            a[t, i + 1] -= r
            b[t, i] -= r
            crossed += r
    assert not pairs and crossed == 365
    print("First and second parts, crossing", sum(a.values()), sum(b.values()), crossed)
    H = hooks(a)
    G = hooks({(t, i + 2): v for (t, i), v in b.items() if v})
    assert all(not q for t, i, q in G)
    return R, a, b, H, G


def adjust(X, R, H, G):
    from dimensions import read, code

    cuts = {}
    for s in X["cut"]:
        v = s.split()
        if v[0] == "nonzero":
            continue
        tag, name, y, m, n, r = v
        t = read(name)
        assert tag == "cut" and int(y) == sum(t) - 2
        assert int(r) == int(m) == H[t, 3, 0]
        cuts[name] = int(r)
        H[t, 3, 0] -= int(r)
    assert cuts == {"BBBBBB": 1, "DDDB": 2}
    trials = {s: int(n) for _, s, n in map(str.split, X["pre"])}
    drops = {}
    for row in X["cross"]:
        v = row.split()

        def val(k):
            return int(v[v.index(k) + 1])

        t = read(v[1])
        assert v[0] == "drop" and val("failure") == 0 and val("n") == trials.pop(v[1])
        assert val("cross") == R[t]["cross"][1]
        d = val("joint") - val("cross")
        assert d == G[t, 3, 0] and val("joint") == val("rows")
        if d:
            drops[v[1]] = d
            if v[1] == "FDBB":
                assert "kernel [ 1 1 1 1]" in row
            G[t, 3, 0] -= d
    assert not trials and drops == {"EDDA": 1, "FDD": 1, "EDCB": 1, "FDBB": 2}
    cuts.update(drops)
    for s, k in cuts.items():
        t = read(s)
        assert H[t, 1, 1] >= k
        H[t, 1, 1] -= k
    for part in [H, G]:
        assert all(n >= 0 for n in part.values())
    return cuts


@cache
def single(u, v, t):
    from dimensions import c

    return sum(
        Fraction(
            c.character(u, x)
            * c.character(v, y)
            * c.character(t, tuple(sorted(x + y, reverse=True))),
            c.cen(x) * c.cen(y),
        )
        for x in c.partitions(sum(u))
        for y in c.partitions(sum(v))
    )


def substitutions(X, a, H):
    from dimensions import read

    out = {}
    for y in [10, 12]:
        for row in X["raw" + str(y)]:
            v = row.split()
            tag, s = v[:2]
            n, b, k, r = map(int, (v[3], v[5], v[7], v[10]))
            assert tag == "raw" and 0 <= b <= n and 0 <= k <= min(n - b, r)
            t = read(s)
            assert sum(t) == y + 2 and level(t) == 30
            h = sum(
                m * single(u, (y - sum(u), 1, 1), t)
                for (u, i), m in a.items()
                if not i and m and sum(u) in range(8, y, 2)
            )
            assert h + b == H[t, 0, 2], (s, h, b, H[t, 0, 2])
            out[s] = k
    assert set(out) == set(
        "BBBBBB BBBBBAA HBBB GCBB FDBB FCCB EEBB EDCB DDDB DDDAA".split()
    )
    return out


def transfer(X, R, a, G):
    from dimensions import read, code
    from limits import vertical

    for (t, i, q), n in G.items():
        if level(t) == 30 and sum(t) - i == 10:
            assert n == sum(vertical(read(s), t) for s in ("FCC", "FDAA"))
    bound = Counter()
    picked = {}
    residual = {}
    for row in X["selection"]:
        tag, s, *v = row.split()
        if tag == "circle":
            w, u, n = v
            assert R[read(u)]["one"][1][2] == int(n)
            bound[s] += a[read(u), 1]
        elif tag == "constrained":
            m, k, e = map(int, v)
            assert e == int(s in ("EDCAA", "DDDAA"))
            assert m >= k == bound[s] - e
            picked[s] = (m, k)
        else:
            assert tag == "select"
            n, m, k, h, r, z, b = map(int, v)
            assert (m, k) == picked.pop(s)
            assert h >= r == a[read(s), 2] and z == n - k - r
            residual[s] = z
    assert not picked
    achieved = set()
    for row in X["transfer"]:
        tag, s, *v = row.split()
        n, m, k, bad, calls, tests = map(int, v)
        assert tag == "transfer" and n == residual.pop(s)
        assert k == G[read(s), 2, 0] == 1
        assert tests >= calls > 0 and (bad or s == "DDDAA")
        achieved.add(s)
    assert not residual and achieved == set("GDAAA FEAAA FDBAA EDCAA DDDAA".split())
    assert {
        code(t)
        for (t, i, q), n in G.items()
        if level(t) == 30 and n and sum(t) - i == 12
    } == achieved | {"FCCB", "EDCB"}


def products(X, R, a):
    from dimensions import read

    out = {}
    for s in X["quadratic"]:
        tag, name, *z = s.split()
        h, m, r, k = map(int, z)
        assert tag == "quadratic" and h >= m == a[read(name), 1] == r + 1 and k == 1
        out[name] = k
    for row in X["products"]:
        v = row.split()
        assert v[0] == "products" and v[-2] == "joint"
        z = int(v[-1])
        assert 0 <= z <= int(v[3]) <= int(v[2])
        assert z <= sum(map(int, v[5:-2:3]))
        out[v[1]] = z
    assert out == dict(EBBBB=1, DCBBB=1, GCBB=3, HBBB=1, EEBB=0, FCCB=2, EDCB=1, FDBB=2)
    return Counter(out)


def finite(D, p):
    from dimensions import read

    upper = {}
    for line in (DATA / "finite.txt").read_text().splitlines():
        prime, s, y, n, incoming, outgoing, h = map(str, line.split())
        if prime != p:
            continue
        y, n, i, k, h = map(int, (y, n, incoming, outgoing, h))
        t = read(s)
        assert n == D[t]["finite"][y] == i + k + h and 0 <= h and i >= 0 and k >= 0
        upper[t, y + 1] = h
    assert {
        (s, y): upper[read(s), y]
        for s, y in (("CCCBB", 10), ("FCCB", 12), ("EDCB", 12))
    } == {("CCCBB", 10): 1, ("FCCB", 12): 2, ("EDCB", 12): 1}
    assert len(upper) == 3
    return upper


def construct(p, D, first, prior):
    from dimensions import code, read, terminal, REGION
    from limits import vertical
    import native

    raw = gzip.decompress((DATA / f"reduction-{p}.json.gz").read_bytes())
    report = json.loads(raw)
    X = report["tests"]
    R, a, b, H, G = ranks(report, first, prior)
    cuts = adjust(X, R, H, G)
    extra = substitutions(X, a, H)
    transfer(X, R, a, G)
    lower = products(X, R, a)
    direct = finite(D, p)
    diag = native.diag()
    bm = pinned()
    assert set(bm) == {t for t in REGION if sum(t) == 15} and len(bm) == 27
    new = {t for t in REGION if t not in prior and t not in bm}
    assert len(new) == 39 and all(level(t) == 30 for t in new)
    ideal = Counter()
    for part in [H, G]:
        for (t, i, q), n in part.items():
            ideal[t, sum(t) - i - q] += n
    assert +Counter({(code(t), y): n for (t, y), n in ideal.items() if y % 2}) == {
        ("ECCAA", 11): 1,
        ("FCCAA", 11): 1,
        ("EDCAA", 11): 1,
    }
    for t, v in prior.items():
        assert [ideal[t, y] for y in range(sum(t) + 1)] == v["ideal_H"]
    defects = Counter()
    totals = Counter()
    for t in sorted(new):
        v = D[t]
        s = code(t)
        d = sum(t)
        assert terminal(t) == v["stable"][-1] - ideal[t, d]
        for y in range(d + 1):
            h = ideal[t, y]
            if y % 2:
                defects[t, y] = h
                assert h == int(y == 11 and vertical(read("ECCAA"), t))
                continue
            i = d - y
            deficit = max(0, h + diag[t, y] - v["stable"][y])
            if y == 12:
                deficit = max(deficit, lower[s])
            if y == 10:
                deficit = max(
                    deficit, sum(vertical(read(b), t) for b in ("EBBB", "CBBBB"))
                )
            if i > 0:
                a0, k, r, n = R[t]["operation"].get(i, (0, 0, 0, 0))
                assert a0 == a[t, i] and 0 <= k <= a0 and k + r <= n
                r = max(r, extra.get(s, 0) if i == 2 else 0)
                assert 0 <= r <= H[t, i - 1, 1], (s, i, r, H[t, i - 1, 1])
                cap = a0 - k + H[t, i - 1, 1] - r
                if (t, y) in direct:
                    cap = direct[t, y]
            else:
                cap = 0
            assert deficit == cap, (s, y, h, deficit, cap)
            defects[t, y] = cap
            if cap:
                totals[s, y] = cap
    print("Even kernels", sorted(totals.items()))
    assert sum(totals.values()) == 16
    for t, z in bm.items():
        v = D[t]
        prev = 0
        for y, n in enumerate(v["finite"]):
            q = z.get(y, Counter())
            assert q["cochains"] == n and q["cohomology"] == q["proper_products"]
            assert n == prev + q["outgoing"] + q["cohomology"] and prev == q["incoming"]
            prev = q["outgoing"]
            h = v["stable"][y] - q["cohomology"]
            assert h >= 0
            ideal[t, y] = h
        assert not prev
    rows = []
    for t in REGION:
        v = D[t].copy()
        if t in prior:
            q = prior[t]
            for k in ["stable", "finite", "cover", "relations"]:
                assert v[k] == q[k]
            rows.append(q)
            continue
        d = sum(t)
        v["checks"] = R[t] if t in R else {"bmn": 30}
        v["ideal_H"] = [ideal[t, y] for y in range(d + 1)]
        v["ideal_kernel"] = [defects[t, y] for y in range(d + 1)]
        v["ideal_out"] = native.ranks(v["relations"], v["ideal_H"])
        v["cover_out"] = native.ranks(v["cover"], v["stable"])
        for k in native.KEYS[8:]:
            v[k] = []
        for y, n in enumerate(v["stable"]):
            assert 0 <= defects[t, y] <= ideal[t, y]
            st = n - ideal[t, y] + defects[t, y]
            h = st + defects[t, y + 1]
            assert n >= st >= diag[t, y]
            conn = int(y in (2, 4, 6) and t == (y,) + (1,) * (d - y))
            prod = st - conn + (lower[code(t)] if y == 11 else 0)
            seed = int(y == 11 and code(t) == "EEBB")
            assert 0 <= st - conn <= prod <= h and prod + conn + seed <= h
            if y == 11:
                assert prod + seed == h
            if t in bm:
                assert h == prod == bm[t].get(y, Counter())["cohomology"]
            for k, c in zip(
                native.KEYS[8:], (h, st, prod, st - conn, seed), strict=True
            ):
                v[k].append(c)
        v["Q0_out"] = native.ranks(v["finite"], v["H"])
        for line in (DATA / "finite.txt").read_text().splitlines():
            prime, s, y, n, left, right, h = line.split()
            if prime == p and code(t) == s:
                y = int(y)
                assert [v["Q0_out"][y - 1], v["Q0_out"][y], v["H"][y]] == list(
                    map(int, (left, right, h))
                )
        rows.append(v)
    return sorted(rows, key=lambda v: (sum(v["t"]), tuple(v["t"])))


def primitive(rows):
    from dimensions import read, code
    from limits import vertical

    t = read("EEBB")
    v = {tuple(w["t"]): w for w in rows}
    q = v[t]
    assert [
        q[k][12] for k in ["stable", "ideal_H", "ideal_kernel", "stable_image"]
    ] == [50, 36, 1, 15]
    assert [q[k][11] for k in ["H", "stable_image", "products", "seeds"]] == [
        1,
        0,
        0,
        1,
    ]
    assert not v[read("FFC")]["H"][11]

    def inside(u):
        return len(u) <= len(t) and all(a <= b for a, b in zip(u, t))

    # At this length all possible proper products must contain one odd factor.
    assert not any(
        v[u]["H"][k] for u in v if inside(u) for k in range(1, min(9, sum(u) + 1), 2)
    )
    assert {
        code(u) for u in v if u != t and inside(u) and sum(u) >= 11 and v[u]["H"][11]
    } == set()
    odd = {code(u) for u in v if inside(u) and sum(u) >= 9 and v[u]["H"][9]}
    assert odd == {"EBBB", "ECBB"}
    assert all(v[read(s)]["H"][9] == 1 for s in odd)
    assert single(read("EBBB"), (2, 1), t) == 0
    assert single(read("ECBB"), (2,), t) == 1
    assert vertical(read("EBBB"), read("ECBB")) and vertical(read("EDBB"), t)
    assert single(read("EBBB"), (2,), read("EDBB")) == 1
    assert single(read("EBBB"), (3,), t) == 1
    print(
        "EEBB at length eleven",
        q["H"][11],
        "products",
        q["products"][11],
        "lowest",
        q["seeds"][11],
    )
    # Test all state arrows from the new nonstable spaces.
    for u, w in v.items():
        if level(u) != 30:
            continue
        for y, h in enumerate(w["H"]):
            if h == w["stable_image"][y]:
                continue
            if y == 11 and w["products"][y] == h:
                continue
            if y == 9:
                assert any(vertical(read(s), u) for s in ("EBBB", "CBBBB"))
            elif y == 10:
                assert vertical(read("ECCAA"), u)
            else:
                assert y == 11 and u == t and t[2] == 2


def run(work, record):
    replay.stage(work, False)
    sys.path.extend(
        str(ALG / name) for name in ["su_windows_20261220", "so11_window_20261220"]
    )
    import native

    native.ROOT = HERE
    from dimensions import check, base

    D = check()
    first = base(D)
    raw = gzip.decompress((PAST / "data/sp3.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "24933246ebe0209776790aab51fc0387ed3dccb8948b30136af4706c2ea862f6"
    )
    prior = {tuple(v["t"]): v for v in json.loads(raw)}
    assert len(prior) == 358
    rows = [construct(p, D, first, prior) for p in ("251", "239")]
    assert rows[0] == rows[1]
    primitive(rows[0])
    native.ROOT = HERE
    native.ledger("sp3", rows[0], record)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise ValueError
    with TemporaryDirectory() as d:
        run(Path(d).resolve(), bool(sys.argv[1:]))
