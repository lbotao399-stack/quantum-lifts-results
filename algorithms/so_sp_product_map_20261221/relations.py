"""Test every leading undotted relation, including the audited rank-three product."""

from paths_local import ALG, SEVEN
from three import W
from cartan import idc, unmarked, ops, iproj, cart, Rows, prim, sortpoly
from products import orbit, mul, trans, square, sumrows
from slots import coding
from collections import Counter
from fractions import Fraction
from itertools import product
from math import lcm
import csv, gzip, hashlib, json


def audited():
    root = ALG / "quantum_ring_strict_audit_20261204"
    data = (root / "direct_marked_polynomials.json.gz").read_bytes()
    receipt = json.loads((root / "direct_marked_receipt.json").read_text())
    assert hashlib.sha256(data).hexdigest() == receipt["export_sha256"]
    p = json.loads(gzip.decompress(data))["polynomials"]["P0"]
    out = Counter()
    for w, c in p:
        s, v = sortpoly(tuple(bytes(coding(l) for l in t) for t in w))
        if s:
            out[v] += s * Fraction(c)
    a = {k: z for k, z in out.items() if z}
    assert (
        len(p) == 1212 and len(a) == 578 and not cart(a, 3) and len(cart(a, 4)) == 370
    )
    return a


def coefficients(a):
    head = (bytes([1, 1]),) * 2
    u, v, w = [
        a.get(head + tuple(bytes.fromhex(x) for x in t.split()), 0)
        for t in ("0202 0205 0405", "0106 0202 0405", "0101 0206 0406")
    ]
    return u, v, w, 6 * u - 3 * v + w


def scalar(requested):
    need = set(requested)
    with gzip.open(SEVEN / "data/so7.csv.gz", "rt") as f:
        for line in csv.DictReader(f):
            q = tuple(
                int(line[k])
                for k in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3")
            )
            if q not in need or int(line["length"]) != sum(q):
                continue
            z = Rows()
            for v in unmarked(q):
                z.add(cart({v: 1}, 3))
            assert len(z.rows) == int(line["stable_image"])
            need.remove(q)
    assert not need
    print("scalar weights checked", len(requested))


def check():
    h = Rows()

    def add(a):
        a = iproj(a, W[0])
        if h.add(a):
            assert not cart(a, 3) and not coefficients(a)[3]

    requested = set()
    for i, j in product(range(2, 5), repeat=2):
        q = list(W[0])
        q[i] -= 1
        q[j] -= 1
        for v in unmarked(tuple(q)):
            if len(v) < 4:
                continue
            requested.add(tuple(q))
            if i < j:
                add(trans(orbit(v), [i, j]))
            if len(v) != 5:
                continue
            for k, t in enumerate(v):
                assert len(t) == 2
                w = list(q)
                for b in t:
                    w[idc.index(b)] -= 1
                requested.add(tuple(w))
                y = orbit(v[:k] + v[k + 1 :])
                u = {(t,): 1}
                add(mul(trans(y, [i]), trans(u, [j])))
                if i < j:
                    add(mul(trans(y, [i, j]), u))
                    add(mul(y, trans(u, [i, j])))
    assert len(h.rows) == 8
    scalar(requested)
    m = Rows()
    base = []
    for row in ops(W[4]):
        a = iproj(row, W[4])
        if m.add(a):
            base.append(a)
    b = square([cart(a, 3) for a in base])
    N, n = b.nullspace()
    assert (len(base), b.nrows(), n) == (17, 9, 8)
    for v in N.transpose().tolist()[:n]:
        u = prim(sumrows(base, v))
        assert not cart(u, 3)
        add(trans(u, [4]))
    assert len(h.rows) == 9
    p = audited()
    d = lcm(*(v.denominator for v in p.values()))
    assert h.add({k: int(d * v) for k, v in p.items()})
    assert coefficients(p) == (
        Fraction(143, 60),
        Fraction(143, 60),
        Fraction(17, 20),
        8,
    )
    print(
        "lower one-translation directions", len(base), "image", b.nrows(), "kernel", n
    )
    print(
        "relations from scalar and one-translation rows",
        8,
        1,
        "with audited product",
        len(h.rows),
    )
    print("u v w and combination", *coefficients(p))


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    check()
