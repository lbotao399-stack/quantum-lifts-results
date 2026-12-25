"""Return all Schur and native counts in the frozen order. Never select only nonzero rows."""

from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
from pages import certify, name, shape, vertical
from aggregate import weights, j
import scope

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
SCOPE_HASH = "4ee30ad73b4009c1904170675c1d6a876c48d6ff6afba54fbf3c864b24a92f7e"


def digest(x):
    return hashlib.sha256(x).hexdigest()


def ranks(C, H):
    out = []
    r = 0
    for n, m in zip(C, H, strict=True):
        r = n - m - r
        assert r >= 0
        out.append(r)
    assert not r
    return out


def public(ideal, primitive, init):
    direct = {13: {shape("GCC")}, 15: {shape("CCCBBB"), shape("ECCBB")}, 17: set()}
    factors = {
        13: direct[13] | {shape("EEC"), shape("ECCB")},
        15: direct[15],
        17: set(),
    }

    def blocks(q, y):
        return {
            name(t): (m, primitive[t, y], weights(t)[q])
            for (t, k), m in ideal.items()
            if k == y and sum(t) == sum(q) and m and q in weights(t)
        }

    assert blocks((0, 0, 7, 3, 3), 13) == {"GCC": (1, 1, 1)}
    assert blocks((5, 5, 3, 1, 1), 15) == {"ECCBB": (2, 1, 1), "CCCBBB": (1, 1, 1)}
    assert blocks((6, 5, 2, 1, 1), 15) == {"CCCBBB": (1, 1, 1)}
    assert 30 * (40 * 80 - 200 * 40) == -144000
    assert ideal[shape("EEE"), 15] == 1 and not primitive[shape("EEE"), 15]
    from spin import hd

    for dest, source in [("EEE", "EEC"), ("ECCBB", "ECCB")]:
        assert [name(s) for s in factors[13] if shape(dest) in hd(s, 2)] == [source]
    assert all(init[u, y] == 1 for y, v in factors.items() for u in v)
    return direct, factors


def diagrams():
    ideal, primitive, init, checks = certify()
    direct, factors = public(ideal, primitive, init)
    table = json.load(open("spectrum.json"))
    assert len(table) == 877
    for item in table:
        t = tuple(item["t"])
        d = sum(t)
        i = [ideal[t, y] for y in range(d + 1)]
        item["ideal_H"] = i
        item["cover_out"] = ranks(item["cover"], item["stable"])
        item["ideal_out"] = ranks(item["relations"], i)
        item["checks"] = checks[t]
        h = []
        s = []
        p = []
        u = []
        known = []
        extended = []
        root = []
        for y, b in enumerate(item["stable"]):
            if y % 2:
                assert not b
                full = image = proper = stable_proper = first = second = new = 0
            else:
                image = b - i[y]
                extra = ideal[t, y + 1]
                full = image + extra
                hook = int(2 <= y <= 10 and t == (y,) + (1,) * (d - y))
                stable_proper = image - hook - int(not d)
                proper = stable_proper + extra - primitive[t, y + 1]
                assert (
                    0 <= stable_proper <= image <= full
                    and stable_proper <= proper <= full
                )
                first = sum(vertical(w, t) for w in direct.get(y + 1, ()))
                second = sum(vertical(w, t) for w in factors.get(y + 1, ()))
                new = init.get((t, y + 1), 0)
                assert (
                    0 <= first <= second <= primitive[t, y + 1]
                    and new <= primitive[t, y + 1]
                )
            h.append(full)
            s.append(image)
            p.append(proper)
            u.append(stable_proper)
            known.append(first)
            extended.append(second)
            root.append(new)
        item.update(
            H=h,
            stable_image=s,
            products=p,
            stable_products=u,
            public=known,
            factors=extended,
            roots=root,
            Q0_out=ranks(item["finite"], h),
        )
        if name(t) == "GCC":
            assert (h[12], s[12]) == (23, 22)
        if name(t) == "EEE":
            assert (
                item["relations"][12:] == [3, 7, 21, 17] and item["ideal_out"][14] == 16
            )
    assert sum(sum(v["roots"]) for v in table) == 15
    return table


keys = "cover finite relations cover_out ideal_out ideal_H stable Q0_out H stable_image products stable_products public factors roots".split()


def orbit(q):
    return tuple(sorted(q[:2], reverse=True) + sorted(q[2:], reverse=True))


def evaluate(table):
    state = defaultdict(Counter)
    for item in table:
        t = tuple(item["t"])
        qs = [(q, v) for q, v in weights(t).items() if j(q) <= 36 and q == orbit(q)]
        assert qs
        for y in range(sum(t) + 1):
            cells = [(k, item[k][y]) for k in keys if item[k][y]]
            if not cells:
                continue
            for q, v in qs:
                a = state[q, y]
                for k, n in cells:
                    a[k] += v * n
    return state


def dotted(state, q, y):
    def prev(a, b):
        r = (q[0] - a, q[1] - b) + q[2:]
        if min(r) < 0 or not any(r):
            return Counter()
        return state.get((orbit(r), y), Counter())

    l, m, r = prev(1, 0), prev(0, 1), prev(1, 1)
    return Counter(
        {
            k: l[k] + m[k] - r[k]
            for k in [
                "H",
                "stable_image",
                "products",
                "stable_products",
                "public",
                "factors",
            ]
        }
    )


def native(table):
    raw = "".join(scope.blocks()).encode()
    assert digest(raw) == SCOPE_HASH and raw == gzip.decompress(
        (ROOT / "scope.csv.gz").read_bytes()
    )
    src = csv.reader(io.StringIO(raw.decode()))
    header = (
        next(src)
        + (
            "stable_cochains finite_cochains finite_identities stable_Q0_out ideal_Q0_out ideal_H stable_H Q0_in Q0_out classical stable_image proper_products stable_products translations translated_stable translated_products translated_stable_products outside_stable outside_products outside_products_and_translations outside_stable_and_products outside_stable_products_and_translations public_mod_stable_products public_with_factors_mod_stable_products quotient_by_known_and_products quotient_including_factors quotient_by_known_products_and_translations quotient_including_factors_and_translations primary_mod_stable_products"
        ).split()
    )
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(header)
    state = evaluate(table)
    counts = defaultdict(Counter)
    charges = Counter()
    empty = Counter()
    for line in src:
        level, a, b, i, k, h, y, sign = map(int, line)
        q = (a, b, i, k, h)
        r = orbit(q)
        assert level == j(q) and sign == 1
        row = state.get((r, y), empty)
        prev = state.get((r, y - 1), empty)
        D = dotted(state, q, y)
        H, S, P, U = (
            row[m] for m in ("H", "stable_image", "products", "stable_products")
        )
        T, A, B, C = (
            D[m] for m in ("H", "stable_image", "products", "stable_products")
        )
        assert H == row["finite"] - prev["Q0_out"] - row["Q0_out"]
        assert row["finite"] + row["relations"] == row["cover"]
        assert 0 <= C <= A <= T <= H and C <= B <= T and C <= U and B <= P and A <= S
        assert A + B - C <= T and S + P - U <= H and P + T - B <= H
        exc = H - S - P + U
        joint = exc - T + A + B - C
        old = row["public"]
        close = row["factors"]
        assert 0 <= D["public"] <= old <= close <= exc
        direct = joint - old + D["public"]
        extended = joint - close + D["factors"]
        assert 0 <= extended <= direct <= joint <= exc and extended <= exc - close
        assert 0 <= row["roots"] <= joint
        body = [row[m] for m in keys[:7]] + [
            prev["Q0_out"],
            row["Q0_out"],
            H,
            S,
            P,
            U,
            T,
            A,
            B,
            C,
            H - S,
            H - P,
            H - P - T + B,
            exc,
            joint,
            old,
            close,
            exc - old,
            exc - close,
            direct,
            extended,
            row["roots"],
        ]
        assert len(body) == len(header) - len(line) and min(body) >= 0
        writer.writerow([*line, *body])
        c = counts[level]
        c.update(dict(zip(header[8:], body, strict=True)))
        c["blocks"] += 1
        c["zero_cochains"] += int(not row["finite"])
        c["nonzero_blocks"] += int(H > 0)
        charges[q] += H
    for q, m in charges.items():
        counts[j(q)]["charges"] += 1
        counts[j(q)]["nonzero_charges"] += int(m > 0)
    totals = Counter()
    for row in counts.values():
        totals.update(row)
    assert totals["blocks"] == 219464 and totals["charges"] == 15834
    assert state[(0, 0, 7, 3, 3), 12]["H"] == 1130
    assert state[(0, 0, 7, 3, 3), 12]["stable_image"] == 1129
    levels = io.StringIO()
    out = csv.writer(levels, lineterminator="\n")
    names = [
        "blocks",
        "charges",
        "nonzero_charges",
        "nonzero_blocks",
        "zero_cochains",
    ] + header[8:]
    out.writerow(["j", *names])
    for j0 in range(37):
        out.writerow([j0, *[counts[j0][k] for k in names]])
    return stream.getvalue().encode(), levels.getvalue().encode(), dict(totals)


def main():
    assert sys.argv[1:] in ([], ["--record"])
    table = diagrams()
    raw, levels, summary = native(table)
    t = json.dumps(table, separators=(",", ":"), sort_keys=True).encode()
    result = {
        "scope_sha256": SCOPE_HASH,
        "native_sha256": digest(raw),
        "diagrams_sha256": digest(t),
        "levels_sha256": digest(levels),
        "totals": summary,
    }
    data = {
        "so11.csv.gz": raw,
        "so11.json.gz": t,
        "levels.csv": levels,
        "summary.json": (json.dumps(result, sort_keys=True, indent=2) + "\n").encode(),
    }
    if sys.argv[1:]:
        DATA.mkdir(exist_ok=True)
    for k, v in data.items():
        f = DATA / k
        if sys.argv[1:]:
            f.write_bytes(gzip.compress(v, mtime=0) if k.endswith(".gz") else v)
        expected = (
            gzip.decompress(f.read_bytes()) if k.endswith(".gz") else f.read_bytes()
        )
        assert v == expected, k
        print("uncompressed", k, len(v), digest(v))
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
